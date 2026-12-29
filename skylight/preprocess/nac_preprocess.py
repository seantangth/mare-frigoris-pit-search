#!/usr/bin/env python3
"""Turn LROC NAC EDR images into 8-bit GeoTIFF tiles, unattended.

For each product:
  fetch EDR -> lronac2isis -> spiceinit (web) -> lronaccal -> lronacecho
  -> mosrange (map file for this image) -> cam2map -> stats
  -> gdal_translate (8-bit) -> gdal_translate (pixel size) -> cut tiles.

The default settings repeat the commands of the ESSA authors' public scripts
(github.com/dlecorre387/Planetary-Image-Processing, commit 0b072f0:
LROC_NAC_process_and_convert.sh and downscale.sh): an equirectangular map made
by mosrange for each image, projection at the image's own resolution, a linear
stretch of the whole image's minimum..maximum to 0..255 by `gdal_translate
-scale`, then `gdal_translate -tr R R -r cubicspline` to the tile pixel size.

Every step is timed; its peak memory, exit code and output sizes are recorded.
Intermediate files are deleted as soon as the next step has succeeded.

Products can be given as
  M181545193RE                      a bare product id (looked up, see --resolver)
  M181545193RE=https://.../X.IMG    id and download address
  /path/to/M181545193RE.IMG         a file already on disk
or in a list file (--list): one of the forms above per line, "id,url" lines,
or a CSV whose header has an `edr_product_id` column and optionally `edr_url`.

This driver needs only the Python standard library. The ISIS programs must be
on PATH with ISISROOT and ISISDATA set; the tile step (tile_geotiff.py, next to
this file) needs rasterio and numpy.

Exit codes
  0  every product finished
  2  bad arguments or an unreadable list
  3  preflight failed (a program, a data folder or a server is missing)
  4  some products failed, at least one finished
  5  every product failed
"""
import argparse
import csv
import datetime
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

EXIT_OK = 0
EXIT_USAGE = 2
EXIT_PREFLIGHT = 3
EXIT_SOME_FAILED = 4
EXIT_ALL_FAILED = 5

HERE = os.path.dirname(os.path.abspath(__file__))
PRODUCT_RE = re.compile(r"^M\d{9,10}[LR]E$")
ISIS_PROGRAMS = ["lronac2isis", "spiceinit", "lronaccal", "lronacecho", "mosrange", "cam2map", "stats", "percent"]
GDAL_PROGRAMS = ["gdal_translate"]
SPECIAL_PIXEL_KEYS = ("LisPixels", "LrsPixels", "HisPixels", "HrsPixels")
ESSA_TILE = 2048
DEFAULT_SPICE_URL = "https://astrogeology.usgs.gov/apis/ale/v0.9.1/spiceserver/"
DEFAULT_ODE_URL = "https://oderest.rsl.wustl.edu/live2/"
DEFAULT_EDR_HOST = "https://pds.lroc.im-ldi.com/"
USER_AGENT = "nac-preprocess/1 (python-urllib)"
SUMMARY_FIELDS = [
    "product_id", "status", "failed_step", "seconds_total", "tiles_written", "tiles_skipped_empty",
    "native_pixel_m", "stretch_mode", "stretch_low", "stretch_high", "dn_p01", "dn_p50", "dn_p99",
    "peak_step_rss_mb", "peak_work_gb", "edr_bytes", "error",
]


class UsageError(Exception):
    pass


class StepFailed(Exception):
    def __init__(self, step, message):
        Exception.__init__(self, message)
        self.step = step


# ---------------------------------------------------------------- small helpers

def utc_now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


class Log:
    def __init__(self, path):
        self.path = path

    def __call__(self, msg):
        line = "%s  %s" % (utc_now(), msg)
        print(line, flush=True)
        if self.path:
            with open(self.path, "a") as fh:
                fh.write(line + "\n")


def file_size(path):
    try:
        return os.path.getsize(path)
    except OSError:
        return None


def dir_size(path):
    total = 0
    for root, _dirs, files in os.walk(path):
        for name in files:
            try:
                total += os.path.getsize(os.path.join(root, name))
            except OSError:
                pass
    return total


def remove_quietly(path):
    try:
        if os.path.isdir(path):
            shutil.rmtree(path)
        elif os.path.exists(path):
            os.remove(path)
    except OSError:
        pass


def tail_of(path, n_bytes=1500):
    try:
        with open(path, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            size = fh.tell()
            fh.seek(max(0, size - n_bytes))
            return fh.read().decode("utf-8", "replace").strip()
    except OSError:
        return ""


def plain_number(value):
    """A float as plain decimal text, without an exponent, for a command line."""
    text = ("%.10f" % value).rstrip("0").rstrip(".")
    return text if text not in ("", "-", "-0") else "0"


def parse_pvl_values(text):
    """Keyword = value pairs of an ISIS PVL text as a dict; numbers become floats.
    Units in <...> and brackets are dropped. Later keywords win."""
    out = {}
    for m in re.finditer(r"^\s*([A-Za-z][A-Za-z0-9_]*)\s*=\s*(.+?)\s*$", text, re.M):
        raw = re.sub(r"<[^>]*>", "", m.group(2)).strip().strip("\"")
        try:
            out[m.group(1)] = float(raw)
        except ValueError:
            out[m.group(1)] = raw
    return out


def needed_programs(cfg):
    """The programs this run will call, in the order of the steps."""
    progs = ["lronac2isis", "spiceinit", "lronaccal", "lronacecho"]
    if uses_mosrange(cfg):
        progs.append("mosrange")
    progs += ["cam2map", "stats"]
    if cfg.stretch_mode == "percent":
        progs.append("percent")
    return progs + GDAL_PROGRAMS


def uses_mosrange(cfg):
    return not cfg.map_file and cfg.projection == "equirectangular"


def rss_mb(ru_maxrss):
    # Linux reports kilobytes, macOS reports bytes.
    return ru_maxrss / (1024.0 * 1024.0) if sys.platform == "darwin" else ru_maxrss / 1024.0


def run_command(cmd, log_path, cwd, env, timeout):
    """Run one program. Returns (exit_code, seconds, peak_rss_mb, timed_out)."""
    t0 = time.monotonic()
    timed_out = False
    with open(log_path, "ab") as lf:
        lf.write(("\n$ %s\n" % " ".join(cmd)).encode())
        lf.flush()
        try:
            proc = subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT, cwd=cwd, env=env,
                                    start_new_session=True)
        except OSError as e:
            lf.write(("could not start: %s\n" % e).encode())
            return 127, time.monotonic() - t0, 0.0, False
        deadline = t0 + timeout if timeout else None
        while True:
            pid, status, ru = os.wait4(proc.pid, os.WNOHANG)
            if pid != 0:
                break
            if deadline is not None and time.monotonic() > deadline:
                timed_out = True
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except OSError:
                    pass
                pid, status, ru = os.wait4(proc.pid, 0)
                break
            time.sleep(0.2)
        code = os.waitstatus_to_exitcode(status)
        proc.returncode = code
        if timed_out:
            lf.write(("stopped after %d s (time limit)\n" % timeout).encode())
    return code, time.monotonic() - t0, rss_mb(ru.ru_maxrss), timed_out


def http_get(url, timeout, max_bytes=4 * 1024 * 1024):
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.status if hasattr(resp, "status") else 200, resp.read(max_bytes)


# ---------------------------------------------------------------- product list

def parse_product_spec(text):
    """Return a dict {id, url, path} from one product specification."""
    text = text.strip()
    if not text:
        raise UsageError("empty product specification")
    url = path = None
    if "=" in text and not text.lower().startswith(("http://", "https://", "file://")):
        pid, url = text.split("=", 1)
    elif "," in text:
        pid, url = text.split(",", 1)
    elif text.lower().startswith(("http://", "https://", "file://")):
        url = text
        pid = os.path.basename(urllib.parse.urlparse(text).path)
    elif "/" in text or text.upper().endswith(".IMG"):
        path = text
        pid = os.path.basename(text)
    else:
        pid = text
    pid = pid.strip()
    if pid.upper().endswith(".IMG"):
        pid = pid[:-4]
    pid = pid.upper()
    url = url.strip() if url else None
    if not PRODUCT_RE.match(pid):
        raise UsageError("not an LROC NAC EDR product id: %r (expected something like M181545193RE)" % pid)
    return {"id": pid, "url": url or None, "path": path}


def read_list(path):
    """Read a list file: plain lines, or a CSV with an edr_product_id column."""
    try:
        with open(path, newline="", encoding="utf-8-sig") as fh:
            lines = fh.read().splitlines()
    except OSError as e:
        raise UsageError("cannot read list file %s: %s" % (path, e))
    rows = [ln for ln in lines if ln.strip() and not ln.lstrip().startswith("#")]
    if not rows:
        raise UsageError("list file %s has no products" % path)
    header = [h.strip().lower() for h in rows[0].split(",")]
    products = []
    if "edr_product_id" in header:
        for rec in csv.DictReader(rows):
            rec = {(k or "").strip().lower(): (v or "").strip() for k, v in rec.items()}
            if not rec.get("edr_product_id"):
                continue
            spec = parse_product_spec(rec["edr_product_id"])
            spec["url"] = rec.get("edr_url") or None
            products.append(spec)
    else:
        for ln in rows:
            products.append(parse_product_spec(ln))
    return products


def unique_products(products):
    seen, out = set(), []
    for p in products:
        if p["id"] not in seen:
            seen.add(p["id"])
            out.append(p)
    return out


# ---------------------------------------------------------------- EDR handling

def pds_label_size(path):
    """Expected file size from the PDS label at the start of an EDR, or None."""
    try:
        with open(path, "rb") as fh:
            head = fh.read(16384).decode("ascii", "replace")
    except OSError:
        return None
    rb = re.search(r"^\s*RECORD_BYTES\s*=\s*(\d+)", head, re.M)
    fr = re.search(r"^\s*FILE_RECORDS\s*=\s*(\d+)", head, re.M)
    if not rb or not fr:
        return None
    return int(rb.group(1)) * int(fr.group(1))


def resolve_with_ode(pid, ode_url, timeout):
    """Ask the PDS Geosciences Node's ODE service for the EDR file address."""
    query = urllib.parse.urlencode({
        "query": "product", "odemetadb": "moon", "pdsid": "NAC." + pid, "results": "f", "output": "JSON",
    })
    _status, body = http_get(ode_url.rstrip("?") + "?" + query, timeout)
    data = json.loads(body.decode("utf-8", "replace"))
    products = data.get("ODEResults", {}).get("Products")
    if not isinstance(products, dict):
        raise RuntimeError("ODE has no product %s" % pid)
    prod = products.get("Product")
    prod = prod[0] if isinstance(prod, list) else prod
    files = prod.get("Product_files", {}).get("Product_file", [])
    files = [files] if isinstance(files, dict) else files
    for f in files:
        name = (f.get("FileName") or "").upper()
        if name == pid + ".IMG" and f.get("URL"):
            return f["URL"]
    raise RuntimeError("ODE lists no %s.IMG for %s" % (pid, pid))


def download(url, dest, timeout, tries, log):
    part = dest + ".part"
    last = None
    for attempt in range(1, tries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp, open(part, "wb") as out:
                shutil.copyfileobj(resp, out, 1024 * 1024)
            os.replace(part, dest)
            return attempt
        except (urllib.error.URLError, OSError, ValueError) as e:
            last = e
            remove_quietly(part)
            log("   download attempt %d of %d failed: %s" % (attempt, tries, e))
            if attempt < tries:
                time.sleep(min(60, 10 * attempt))
    raise RuntimeError("download failed after %d tries: %s" % (tries, last))


# ---------------------------------------------------------------- preflight

def preflight(cfg, need_ode):
    """Check programs, folders and servers. Returns (ok, list of check dicts)."""
    checks = []

    def add(name, ok, detail, required=True):
        checks.append({"check": name, "ok": bool(ok), "required": required, "detail": detail})

    for prog in needed_programs(cfg):
        where = shutil.which(prog)
        add("program:" + prog, where is not None, where or "not on PATH")

    isisroot = os.environ.get("ISISROOT")
    add("env:ISISROOT", bool(isisroot) and os.path.isdir(isisroot), isisroot or "not set")
    version = None
    if isisroot:
        for name in ("isis_version.txt", "version.txt", "version"):
            p = os.path.join(isisroot, name)
            if os.path.isfile(p):
                with open(p, errors="replace") as fh:
                    version = fh.read(200).split("\n")[0].strip()
                break
    add("isis_version", True, version or "version file not found", required=False)

    isisdata = os.environ.get("ISISDATA")
    add("env:ISISDATA", bool(isisdata) and os.path.isdir(isisdata), isisdata or "not set")
    if isisdata and os.path.isdir(isisdata):
        cal = os.path.join(isisdata, "lro", "calibration")
        names = os.listdir(cal) if os.path.isdir(cal) else []
        add("data:lro/calibration", any(n.startswith("NAC_RadiometricResponsivity.") for n in names),
            "%d files in %s" % (len(names), cal))
        darks = os.path.join(cal, "nac_darks")
        add("data:lro/calibration/nac_darks", os.path.isdir(darks) and len(os.listdir(darks)) > 0, darks)
        lsk = os.path.join(isisdata, "base", "kernels", "lsk")
        add("data:base/kernels/lsk", os.path.isdir(lsk) and any(n.endswith(".tls") for n in os.listdir(lsk)), lsk)
        dems = os.path.join(isisdata, "base", "dems")
        moon = [n for n in (os.listdir(dems) if os.path.isdir(dems) else [])
                if n.lower().startswith(("ldem_", "lro_lola"))]
        add("data:base/dems (Moon)", len(moon) > 0, ", ".join(sorted(moon)) or "no lunar shape model in " + dems)

    code = "import rasterio, numpy; from rasterio.env import Env\n" \
           "with Env() as e:\n    d = e.drivers()\n" \
           "print(rasterio.__version__, rasterio.__gdal_version__, 'ISIS3' in d, 'GTiff' in d)"
    try:
        out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=120)
        ok = out.returncode == 0 and out.stdout.strip().endswith("True True")
        add("python:rasterio", ok, (out.stdout.strip() or out.stderr.strip()[-300:]) +
            "  (rasterio version, GDAL version, reads ISIS cubes, writes GeoTIFF)")
    except Exception as e:  # noqa: BLE001
        add("python:rasterio", False, str(e))
    add("file:tile_geotiff.py", os.path.isfile(os.path.join(HERE, "tile_geotiff.py")), HERE)

    try:
        free = shutil.disk_usage(cfg.workdir).free / 1e9
        add("disk:workdir", free >= cfg.min_free_gb, "%.1f GB free in %s (need %.1f)" % (free, cfg.workdir, cfg.min_free_gb))
    except OSError as e:
        add("disk:workdir", False, str(e))

    if not cfg.offline:
        if cfg.spice == "web":
            try:
                status, body = http_get(cfg.spice_url, cfg.net_timeout, 4096)
                add("server:spice", status == 200, "HTTP %s %s" % (status, body[:160].decode("utf-8", "replace")))
            except Exception as e:  # noqa: BLE001
                add("server:spice", False, "%s: %s" % (cfg.spice_url, e))
        try:
            status, _ = http_get(cfg.edr_host, cfg.net_timeout, 1024)
            add("server:lroc_pds", status == 200, "HTTP %s %s" % (status, cfg.edr_host), required=False)
        except Exception as e:  # noqa: BLE001
            add("server:lroc_pds", False, "%s: %s" % (cfg.edr_host, e), required=False)
        if need_ode:
            try:
                status, _ = http_get(cfg.ode_url + "?query=iipy&odemetadb=moon&output=JSON", cfg.net_timeout, 1024)
                add("server:ode", status == 200, "HTTP %s %s" % (status, cfg.ode_url))
            except Exception as e:  # noqa: BLE001
                add("server:ode", False, "%s: %s" % (cfg.ode_url, e))

    ok = all(c["ok"] for c in checks if c["required"])
    return ok, checks


# ---------------------------------------------------------------- one product

class Product:
    """Runs the steps for one image and keeps the record that is written to JSON."""

    def __init__(self, spec, cfg, log):
        self.spec, self.cfg, self.log = spec, cfg, log
        self.pid = spec["id"]
        self.work = os.path.join(cfg.workdir, self.pid)
        self.logdir = os.path.join(cfg.outdir, "logs", self.pid)
        self.tiledir = os.path.join(cfg.outdir, "tiles", self.pid)
        self.record = {
            "product_id": self.pid, "status": "running", "failed_step": None, "error": None,
            "started_utc": utc_now(), "steps": [], "settings": cfg.settings,
            "peak_work_bytes": 0, "peak_step_rss_mb": 0.0,
        }
        self.step_no = 0
        self.env = dict(os.environ)

    def path(self, name):
        return os.path.join(self.work, name)

    def note_work_size(self):
        self.record["peak_work_bytes"] = max(self.record["peak_work_bytes"], dir_size(self.work))

    def step(self, name, cmd, outputs, timeout=None, tries=1, wait=60):
        """Run one program as a recorded step; raise StepFailed if it does not succeed."""
        self.step_no += 1
        log_path = os.path.join(self.logdir, "%02d_%s.log" % (self.step_no, name))
        timeout = timeout or self.cfg.step_timeout
        entry = {"step": name, "command": " ".join(cmd), "log": os.path.relpath(log_path, self.cfg.outdir),
                 "attempts": 0, "seconds": 0.0, "peak_rss_mb": 0.0, "exit_code": None, "outputs": {}}
        self.record["steps"].append(entry)
        code = None
        for attempt in range(1, tries + 1):
            entry["attempts"] = attempt
            for out in outputs:
                remove_quietly(out)
            code, seconds, rss, timed_out = run_command(cmd, log_path, self.work, self.env, timeout)
            entry["seconds"] = round(entry["seconds"] + seconds, 2)
            entry["peak_rss_mb"] = round(max(entry["peak_rss_mb"], rss), 1)
            entry["exit_code"] = code
            entry["timed_out"] = timed_out
            missing = [o for o in outputs if not file_size(o)]
            if code == 0 and not missing:
                break
            if code == 0 and missing:
                code = -1
                entry["exit_code"] = "0 but no output"
            if attempt < tries:
                self.log("   %s failed (attempt %d of %d); waiting %d s" % (name, attempt, tries, wait))
                time.sleep(wait)
        for out in outputs:
            entry["outputs"][os.path.basename(out)] = file_size(out)
        self.note_work_size()
        self.record["peak_step_rss_mb"] = max(self.record["peak_step_rss_mb"], entry["peak_rss_mb"])
        sizes = ", ".join("%s %.1f MB" % (k, (v or 0) / 1e6) for k, v in entry["outputs"].items())
        self.log("   %-12s %7.1f s  peak %6.0f MB  exit %s  %s" % (name, entry["seconds"], entry["peak_rss_mb"],
                                                                  entry["exit_code"], sizes))
        if code != 0:
            why = "time limit of %d s" % timeout if entry.get("timed_out") else "exit code %s" % entry["exit_code"]
            raise StepFailed(name, "%s failed (%s). Last lines of %s:\n%s"
                             % (name, why, entry["log"], tail_of(log_path)))
        return entry

    def drop(self, *paths):
        if not self.cfg.keep_intermediate:
            for p in paths:
                remove_quietly(p)

    # -- steps

    def fetch(self):
        cfg, spec = self.cfg, self.spec
        t0 = time.monotonic()
        entry = {"step": "fetch", "attempts": 0, "seconds": 0.0, "outputs": {}}
        self.record["steps"].append(entry)
        self.step_no += 1
        downloaded = False
        try:
            candidates = [spec["path"]] if spec.get("path") else []
            candidates.append(os.path.join(cfg.edr_dir, self.pid + ".IMG"))
            img = next((c for c in candidates if c and os.path.isfile(c)), None)
            if spec.get("path") and img != spec["path"]:
                raise RuntimeError("file not found: %s" % spec["path"])
            if img is None:
                url = spec.get("url")
                if not url:
                    if cfg.resolver != "ode" or cfg.offline:
                        raise RuntimeError("no download address for %s: give id=url, a local file, "
                                           "or allow the ODE lookup" % self.pid)
                    url = resolve_with_ode(self.pid, cfg.ode_url, cfg.net_timeout)
                    entry["resolved_by"] = "ode"
                entry["url"] = url
                img = os.path.join(cfg.edr_dir, self.pid + ".IMG")
                entry["attempts"] = download(url, img, cfg.download_timeout, cfg.download_tries, self.log)
                downloaded = True
            size = file_size(img)
            expected = pds_label_size(img)
            entry["outputs"][os.path.basename(img)] = size
            entry["expected_bytes"] = expected
            if expected is None:
                raise RuntimeError("%s has no readable PDS label (RECORD_BYTES / FILE_RECORDS)" % img)
            if size != expected:
                if downloaded:
                    remove_quietly(img)
                raise RuntimeError("%s is %s bytes but its label says %s" % (img, size, expected))
        except Exception as e:  # noqa: BLE001
            entry["seconds"] = round(time.monotonic() - t0, 2)
            entry["exit_code"] = 1
            raise StepFailed("fetch", "fetch failed: %s" % e)
        entry["seconds"] = round(time.monotonic() - t0, 2)
        entry["exit_code"] = 0
        self.record["edr"] = {"path": img, "bytes": size, "downloaded": downloaded, "url": entry.get("url")}
        self.log("   %-12s %7.1f s  %s %.1f MB%s" % ("fetch", entry["seconds"], os.path.basename(img), size / 1e6,
                                                     "" if downloaded else "  (already on disk)"))
        return img, downloaded

    def cube_stats(self, map_cub):
        """ISIS stats on the projected cube: the minimum and maximum of the valid pixels and how
        many special pixels there are. Only used for the record and to spot special pixels, so a
        failure here does not stop the product."""
        out = self.path("stats.pvl")
        try:
            self.step("stats", ["stats", "from=" + map_cub, "to=" + out], [out])
            with open(out, errors="replace") as fh:
                values = parse_pvl_values(fh.read())
        except (StepFailed, OSError) as e:
            self.warn("stats did not give a result (%s); the 8-bit conversion goes ahead without it"
                      % str(e).split("\n")[0])
            return {}
        self.drop(out)
        keep = ("Minimum", "Maximum", "Average", "Median", "TotalPixels", "ValidPixels", "NullPixels") + SPECIAL_PIXEL_KEYS
        info = {k: values[k] for k in keep if isinstance(values.get(k), float)}
        self.record["cube_stats"] = info
        return info

    def warn(self, message):
        self.record.setdefault("warnings", []).append(message)
        self.log("   note: " + message)

    def scale_arguments(self, map_cub, info):
        """The -scale part of the 8-bit conversion, and the record of what was used."""
        cfg = self.cfg
        lo, hi = info.get("Minimum"), info.get("Maximum")
        if cfg.stretch_mode == "fixed":
            lo, hi = cfg.stretch_range
            self.record["stretch"] = {"mode": "fixed", "low": lo, "high": hi}
            return ["-scale", plain_number(lo), plain_number(hi)]
        if cfg.stretch_mode == "percent":
            lo, hi = self.percent_bounds(map_cub)
            return ["-scale", plain_number(lo), plain_number(hi)]
        special = sum(int(info.get(k, 0)) for k in SPECIAL_PIXEL_KEYS)
        if special and lo is not None and hi is not None and hi > lo:
            # GDAL only knows the ISIS NULL value as "no data". Any other special pixel is a huge
            # negative number that a bare -scale could take as the minimum, which would turn the whole
            # image white. So here, and only here, the valid minimum and maximum are given explicitly.
            self.warn("%d special pixels (saturation flags) in the projected image: -scale gets the valid "
                      "minimum and maximum from ISIS stats instead of letting GDAL estimate them" % special)
            self.record["stretch"] = {"mode": "minmax_given", "low": lo, "high": hi, "special_pixels": special}
            return ["-scale", plain_number(lo), plain_number(hi)]
        # The authors' command: GDAL estimates the minimum and maximum itself (from a sample of
        # the image blocks) and does not print them. low/high below are the exact values of the
        # valid pixels from ISIS stats, recorded for reference.
        self.record["stretch"] = {"mode": "minmax", "low": lo, "high": hi,
                                  "note": "bare gdal_translate -scale; low/high are the exact valid minimum "
                                          "and maximum from ISIS stats, GDAL's own estimate can sit inside them"}
        return ["-scale"]

    def percent_bounds(self, map_cub):
        cfg = self.cfg
        out = self.path("percent.txt")
        self.step("percent", ["percent", "from=" + map_cub, "to=" + out,
                              "percentage=%s,%s" % (cfg.stretch_percent[0], cfg.stretch_percent[1])], [out])
        with open(out, errors="replace") as fh:
            text = fh.read()
        m = re.search(r"^\s*Value\s*=\s*\(?([^)\n]*(?:\n[^=)]*)?)\)?", text, re.M)
        try:
            values = [float(v) for v in re.split(r"[,\s]+", m.group(1).strip()) if v]
            lo, hi = values[0], values[1]
        except Exception:  # noqa: BLE001
            raise StepFailed("percent", "could not read two values from percent output:\n%s" % text[:500])
        if not (hi > lo):
            raise StepFailed("percent", "stretch bounds are not increasing: low %r, high %r" % (lo, hi))
        self.record["stretch"] = {"mode": "percent", "percent": list(cfg.stretch_percent), "low": lo, "high": hi}
        self.drop(out)
        return lo, hi

    def run(self):
        cfg = self.cfg
        t0 = time.monotonic()
        remove_quietly(self.work)
        os.makedirs(self.work)
        os.makedirs(self.logdir, exist_ok=True)
        remove_quietly(self.tiledir)
        img = None
        downloaded = False
        try:
            free = shutil.disk_usage(cfg.workdir).free / 1e9
            if free < cfg.min_free_gb:
                raise StepFailed("disk", "only %.1f GB free in %s (need %.1f)" % (free, cfg.workdir, cfg.min_free_gb))
            img, downloaded = self.fetch()

            raw, cal, echo = self.path(self.pid + ".raw.cub"), self.path(self.pid + ".cal.cub"), self.path(self.pid + ".echo.cub")
            mapped, map8 = self.path(self.pid + ".map.cub"), self.path(self.pid + ".map8.tif")
            scaled = self.path(self.pid + ".scaled.tif")

            self.step("lronac2isis", ["lronac2isis", "from=" + img, "to=" + raw], [raw])
            if downloaded and not cfg.keep_edr:
                remove_quietly(img)

            spice = ["spiceinit", "from=" + raw]
            if cfg.spk_smithed:
                spice.append("spksmithed=true")
            if cfg.spice == "web":
                spice += ["web=yes", "url=" + cfg.spice_url]
            self.step("spiceinit", spice, [], timeout=cfg.spice_timeout, tries=cfg.spice_tries, wait=cfg.retry_wait)

            self.step("lronaccal", ["lronaccal", "from=" + raw, "to=" + cal,
                                    "radiometrictype=" + cfg.radiometric.upper()], [cal])
            self.drop(raw)
            self.step("lronacecho", ["lronacecho", "from=" + cal, "to=" + echo], [echo])
            self.drop(cal)

            cam = ["cam2map", "from=" + echo, "to=" + mapped]
            map_file, own_map, lis = cfg.map_file, False, self.path(self.pid + ".lis")
            if uses_mosrange(cfg):
                # one map file per image, as in the authors' script: equirectangular, centred on the
                # image, with the image's own resolution and latitude / longitude range
                map_file, own_map = self.path(self.pid + ".map"), True
                with open(lis, "w") as fh:
                    fh.write(echo + "\n")
                self.step("mosrange", ["mosrange", "fromlist=" + lis, "projection=equirectangular",
                                       "to=" + map_file], [map_file])
                with open(map_file, errors="replace") as fh:
                    values = parse_pvl_values(fh.read())
                self.record["map"] = {k: values[k] for k in (
                    "ProjectionName", "PixelResolution", "CenterLatitude", "CenterLongitude", "MinimumLatitude",
                    "MaximumLatitude", "MinimumLongitude", "MaximumLongitude", "LongitudeDomain") if k in values}
                shutil.copyfile(map_file, os.path.join(self.logdir, self.pid + ".map"))
            if map_file:
                cam.append("map=" + map_file)
            if cfg.patch_size:
                cam += ["warpalgorithm=forwardpatch", "patchsize=%d" % cfg.patch_size]
            if cfg.project_res == "target":
                cam += ["pixres=mpp", "resolution=%s" % cfg.res]
            elif own_map:
                cam.append("matchmap=true")
            else:
                cam.append("pixres=camera")
            self.step("cam2map", cam, [mapped])
            self.drop(echo, lis)
            if own_map:
                self.drop(map_file)

            info = self.cube_stats(mapped)
            scale = self.scale_arguments(mapped, info)
            self.step("to8bit", ["gdal_translate", "-a_nodata", "none", "-of", "GTiff", "-ot", "Byte"] + scale
                      + [mapped, map8], [map8])
            self.drop(mapped)

            tile_input, tile_resampling = map8, cfg.resampling
            if cfg.resampling == "cubicspline":
                tile_resampling = "none"
                if cfg.project_res == "native":
                    # the authors' downscale.sh, including its second -scale
                    self.step("downscale", ["gdal_translate", "-tr", str(cfg.res), str(cfg.res), "-r", "cubicspline",
                                            "-ot", "Byte", "-scale", map8, scaled], [scaled])
                    self.drop(map8)
                    tile_input = scaled

            summary = self.path("tiles_summary.json")
            tile = [sys.executable, os.path.join(HERE, "tile_geotiff.py"), "--input", tile_input,
                    "--out-dir", self.tiledir, "--prefix", self.pid, "--res", str(cfg.res),
                    "--tile", str(cfg.tile), "--overlap", str(cfg.overlap), "--min-valid", str(cfg.min_valid),
                    "--resampling", tile_resampling, "--compress", cfg.tile_compress,
                    "--summary", summary, "--scratch-dir", self.work]
            if cfg.check_point:
                tile.append("--check-point=%s,%s" % cfg.check_point)
            entry = self.step("tiles", tile, [summary])
            with open(summary) as fh:
                ts = json.load(fh)
            ts.pop("tiles", None)
            ts.pop("crs_wkt", None)
            self.record["tiles"] = ts
            entry["outputs"]["tiles_total_bytes"] = dir_size(self.tiledir)
            if ts.get("tiles_written", 0) == 0:
                raise StepFailed("tiles", "no tile had enough data (min valid share %s)" % cfg.min_valid)
            self.drop(tile_input)
            self.record["status"] = "ok"
        except StepFailed as e:
            self.record["status"] = "failed"
            self.record["failed_step"] = e.step
            self.record["error"] = str(e)
            self.log("   FAILED at %s: %s" % (e.step, str(e).split("\n")[0]))
            remove_quietly(self.tiledir)
        except Exception as e:  # noqa: BLE001 - never let one product stop the batch
            self.record["status"] = "failed"
            self.record["failed_step"] = "internal"
            self.record["error"] = "%s: %s" % (type(e).__name__, e)
            self.log("   FAILED (internal): %s" % self.record["error"])
            remove_quietly(self.tiledir)
        finally:
            self.note_work_size()
            if not cfg.keep_intermediate:
                remove_quietly(self.work)
            if img and downloaded and not cfg.keep_edr:
                remove_quietly(img)
            self.record["seconds_total"] = round(time.monotonic() - t0, 1)
            self.record["finished_utc"] = utc_now()
            os.makedirs(os.path.join(cfg.outdir, "products"), exist_ok=True)
            with open(os.path.join(cfg.outdir, "products", self.pid + ".json"), "w") as fh:
                json.dump(self.record, fh, indent=1, sort_keys=True)
        return self.record


# ---------------------------------------------------------------- command line

def pair(text, what):
    try:
        a, b = [float(v) for v in text.split(",")]
    except Exception:
        raise argparse.ArgumentTypeError("%s needs two numbers, e.g. 0.5,99.5" % what)
    return a, b


def build_parser():
    env = os.environ.get
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("products", nargs="*", help="product ids, id=url pairs or .IMG paths")
    p.add_argument("--list", dest="list_file", default=env("NAC_LIST"), help="list file (see above) [NAC_LIST]")
    p.add_argument("--limit", type=int, default=None, help="process at most this many products")
    p.add_argument("--workdir", default=env("NAC_WORKDIR", "work"), help="scratch folder [NAC_WORKDIR, default ./work]")
    p.add_argument("--outdir", default=env("NAC_OUTDIR", "out"), help="result folder [NAC_OUTDIR, default ./out]")
    p.add_argument("--edr-dir", default=env("NAC_EDR_DIR"),
                   help="folder with EDR files; downloads go here too [NAC_EDR_DIR, default <workdir>/edr]")
    p.add_argument("--res", type=float, default=1.5, help="tile pixel size in metres (default 1.5)")
    p.add_argument("--tile", type=int, default=2048, help="tile size in pixels (default 2048)")
    p.add_argument("--overlap", type=int, default=0, help="tile overlap in pixels (default 0)")
    p.add_argument("--min-valid", type=float, default=0.05, help="skip tiles with less data than this share (default 0.05)")
    p.add_argument("--resampling", default="cubicspline",
                   choices=("cubicspline", "auto", "average", "cubic", "bilinear", "lanczos", "nearest"),
                   help="cubicspline (default): the ESSA authors' command, gdal_translate -tr R R -r cubicspline "
                        "-ot Byte -scale, on the 8-bit image. The others are done by the tile step instead "
                        "(auto = average when shrinking, cubic when enlarging)")
    p.add_argument("--tile-compress", default="deflate", choices=("deflate", "lzw", "none"))
    p.add_argument("--project-res", default="native", choices=("native", "target"),
                   help="native: project at the camera resolution, then resample (default); "
                        "target: let cam2map project straight to --res")
    p.add_argument("--projection", default="equirectangular", choices=("equirectangular", "sinusoidal"),
                   help="equirectangular (default): mosrange writes a map file for each image, as in the ESSA "
                        "authors' script; sinusoidal: ISIS's own cam2map template, centred on each image")
    p.add_argument("--map-file", default=env("NAC_MAP_FILE"),
                   help="your own ISIS map template for cam2map, used instead of --projection [NAC_MAP_FILE]")
    p.add_argument("--patch-size", type=int, default=None,
                   help="cam2map warpalgorithm=forwardpatch patchsize=N. Default: not given, ISIS chooses "
                        "(it uses the forward patch method for line-scan cameras anyway)")
    p.add_argument("--stretch-percent", type=lambda s: pair(s, "--stretch-percent"), default=None,
                   help="map these two histogram percentages to 0..255 instead of the whole minimum..maximum "
                        "(e.g. 0.5,99.5)")
    p.add_argument("--stretch-range", type=lambda s: pair(s, "--stretch-range"), default=None,
                   help="map fixed LOW,HIGH values to 0..255 (in the units of the calibrated image)")
    p.add_argument("--radiometric", default="iof", choices=("iof", "radiance"),
                   help="lronaccal output units (default iof). radiance needs no Sun distance")
    p.add_argument("--spice", default="web", choices=("web", "local"),
                   help="web: USGS SPICE web service (default); local: kernels under ISISDATA")
    p.add_argument("--spice-url", default=env("ISIS_SPICE_URL", DEFAULT_SPICE_URL), help="[ISIS_SPICE_URL]")
    p.add_argument("--no-spk-smithed", dest="spk_smithed", action="store_false",
                   help="do not pass spksmithed=true to spiceinit (it is passed by default, as in the ESSA "
                        "authors' script)")
    p.add_argument("--spice-timeout", type=int, default=1500, help="seconds allowed for one spiceinit try (default 1500)")
    p.add_argument("--spice-tries", type=int, default=3)
    p.add_argument("--retry-wait", type=int, default=60, help="seconds between spiceinit tries (default 60)")
    p.add_argument("--step-timeout", type=int, default=7200, help="seconds allowed for any other step (default 7200)")
    p.add_argument("--resolver", default="ode", choices=("ode", "none"),
                   help="how a bare product id is turned into a download address (default ode)")
    p.add_argument("--ode-url", default=env("NAC_ODE_URL", DEFAULT_ODE_URL), help="[NAC_ODE_URL]")
    p.add_argument("--edr-host", default=env("NAC_EDR_HOST", DEFAULT_EDR_HOST),
                   help="address tested in the preflight [NAC_EDR_HOST]")
    p.add_argument("--download-tries", type=int, default=3)
    p.add_argument("--download-timeout", type=int, default=600, help="seconds without data before a download try is given up")
    p.add_argument("--net-timeout", type=int, default=30)
    p.add_argument("--min-free-gb", type=float, default=8.0, help="free space required in the work folder (default 8)")
    p.add_argument("--check-point", type=lambda s: pair(s, "--check-point"), default=None,
                   help="LON,LAT of a feature to locate in the tiles; saves a small PNG around it")
    p.add_argument("--keep-intermediate", action="store_true", help="keep every intermediate file")
    p.add_argument("--keep-edr", action="store_true", help="keep downloaded EDR files")
    p.add_argument("--resume", action="store_true", help="skip products that already finished in --outdir")
    p.add_argument("--offline", action="store_true", help="skip network checks and lookups")
    p.add_argument("--preflight-only", action="store_true", help="run the checks and stop")
    p.add_argument("--skip-preflight", action="store_true")
    return p


def main(argv=None):
    parser = build_parser()
    cfg = parser.parse_args(argv)
    try:
        products = [parse_product_spec(s) for s in cfg.products]
        if cfg.list_file:
            products += read_list(cfg.list_file)
        products = unique_products(products)
        if cfg.limit is not None:
            products = products[:max(0, cfg.limit)]
        if not products and not cfg.preflight_only:
            raise UsageError("no products given")
        if cfg.res <= 0 or cfg.tile <= 0 or not (0 <= cfg.overlap < cfg.tile):
            raise UsageError("check --res, --tile and --overlap")
        if cfg.patch_size is not None and cfg.patch_size < 1:
            raise UsageError("--patch-size must be 1 or more")
        if cfg.stretch_range and cfg.stretch_percent:
            raise UsageError("give --stretch-range or --stretch-percent, not both")
        for name in ("stretch_range", "stretch_percent"):
            value = getattr(cfg, name)
            if value and not value[1] > value[0]:
                raise UsageError("--%s needs LOW smaller than HIGH" % name.replace("_", "-"))
        if cfg.map_file and not os.path.isfile(cfg.map_file):
            raise UsageError("map file not found: %s" % cfg.map_file)
    except UsageError as e:
        print("nac_preprocess: %s" % e, file=sys.stderr)
        return EXIT_USAGE

    cfg.stretch_mode = "fixed" if cfg.stretch_range else ("percent" if cfg.stretch_percent else "minmax")
    cfg.workdir = os.path.abspath(cfg.workdir)
    cfg.outdir = os.path.abspath(cfg.outdir)
    cfg.edr_dir = os.path.abspath(cfg.edr_dir) if cfg.edr_dir else os.path.join(cfg.workdir, "edr")
    if cfg.map_file:
        cfg.map_file = os.path.abspath(cfg.map_file)
    for d in (cfg.workdir, cfg.outdir, cfg.edr_dir):
        os.makedirs(d, exist_ok=True)
    cfg.settings = {k: getattr(cfg, k) for k in (
        "res", "tile", "overlap", "min_valid", "resampling", "tile_compress", "project_res", "projection",
        "map_file", "patch_size", "stretch_mode", "stretch_percent", "stretch_range", "radiometric", "spice",
        "spice_url", "spk_smithed")}
    log = Log(os.path.join(cfg.outdir, "run_log.txt"))
    log("nac_preprocess start: %d product(s), work %s, out %s" % (len(products), cfg.workdir, cfg.outdir))
    if cfg.tile != ESSA_TILE:
        log("note: tiles are %d px; the ESSA inference script only accepts %d x %d tiles"
            % (cfg.tile, ESSA_TILE, ESSA_TILE))

    if not cfg.skip_preflight:
        need_ode = cfg.resolver == "ode" and any(
            not p.get("url") and not p.get("path") and not os.path.isfile(os.path.join(cfg.edr_dir, p["id"] + ".IMG"))
            for p in products)
        ok, checks = preflight(cfg, need_ode)
        with open(os.path.join(cfg.outdir, "preflight.json"), "w") as fh:
            json.dump({"ok": ok, "checked_utc": utc_now(), "checks": checks}, fh, indent=1)
        for c in checks:
            log("preflight %-4s %-34s %s" % ("ok" if c["ok"] else ("FAIL" if c["required"] else "warn"),
                                             c["check"], c["detail"]))
        if not ok:
            log("preflight failed; nothing was processed")
            return EXIT_PREFLIGHT
    if cfg.preflight_only:
        log("preflight passed")
        return EXIT_OK

    records = []
    for i, spec in enumerate(products, 1):
        done = os.path.join(cfg.outdir, "products", spec["id"] + ".json")
        if cfg.resume and os.path.isfile(done):
            try:
                with open(done) as fh:
                    old = json.load(fh)
            except (OSError, ValueError):
                old = {}
            if old.get("status") == "ok":
                log("[%d/%d] %s already finished, skipped" % (i, len(products), spec["id"]))
                old["resumed"] = True
                records.append(old)
                continue
        log("[%d/%d] %s" % (i, len(products), spec["id"]))
        records.append(Product(spec, cfg, log).run())

    n_ok = sum(1 for r in records if r["status"] == "ok")
    n_bad = len(records) - n_ok
    rows = []
    for r in records:
        tiles = r.get("tiles") or {}
        stretch = r.get("stretch") or {}
        native = tiles.get("native_pixel_m") or []
        rows.append({
            "product_id": r["product_id"], "status": r["status"], "failed_step": r.get("failed_step") or "",
            "seconds_total": r.get("seconds_total"), "tiles_written": tiles.get("tiles_written", 0),
            "tiles_skipped_empty": tiles.get("tiles_skipped_empty", 0),
            "native_pixel_m": "x".join("%.3f" % v for v in native),
            "stretch_mode": stretch.get("mode", ""),
            "stretch_low": "" if stretch.get("low") is None else stretch.get("low"),
            "stretch_high": "" if stretch.get("high") is None else stretch.get("high"),
            "dn_p01": (tiles.get("dn") or {}).get("p01", ""), "dn_p50": (tiles.get("dn") or {}).get("p50", ""),
            "dn_p99": (tiles.get("dn") or {}).get("p99", ""),
            "peak_step_rss_mb": r.get("peak_step_rss_mb"), "peak_work_gb": round(r.get("peak_work_bytes", 0) / 1e9, 3),
            "edr_bytes": (r.get("edr") or {}).get("bytes", ""),
            "error": (r.get("error") or "").split("\n")[0][:300],
        })
    with open(os.path.join(cfg.outdir, "run_summary.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=SUMMARY_FIELDS)
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(cfg.outdir, "run_summary.json"), "w") as fh:
        json.dump({"finished_utc": utc_now(), "products": len(records), "ok": n_ok, "failed": n_bad,
                   "settings": cfg.settings, "rows": rows}, fh, indent=1)
    log("done: %d finished, %d failed" % (n_ok, n_bad))
    if n_bad == 0:
        return EXIT_OK
    return EXIT_SOME_FAILED if n_ok else EXIT_ALL_FAILED


if __name__ == "__main__":
    sys.exit(main())
