#!/usr/bin/env python3
"""Scores of the blind set. Standard library only.  
  score_readers.py data/validation/reader_test/key.csv data/inspection.csv data/validation/reader_test/answers.csv [answers_B.csv ...] > result.json
The tick page calls a pit "skylight"; both words count.
Per reader: share of real pits called pit (hit rate), share of the others called pit (false alarm), "cannot tell".
Between two readers: agreement on pit / not a pit and Cohen's kappa with a bootstrap interval; "cannot tell" counts as not a pit,
and is also given on its own. For the first reader the repeats are compared with the earlier verdict in inspection.csv.
The number for the abstract is hit_rate_per_pit: views of one pit are averaged first, interval with n = pits. New detections have no answer in the key: there the
reader's answer is the verdict, and it counts in no rate.
The first reader's answers count as independent of the second's only if both worked alone. A program is not a reader."""
import csv, json, os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); from score_known_pits import cp


def kappa(x, y):
    n = len(x); po = sum(a == b for a, b in zip(x, y)) / n; pe = sum((x.count(c) / n) * (y.count(c) / n) for c in set(x) | set(y))
    return 1. if pe == 1 else (po - pe) / (1 - pe)


def share(v): return dict(n=len(v), yes=sum(v), share=round(sum(v) / len(v), 3), exact95=cp(sum(v), len(v))) if v else None


def main(argv):
    read = lambda p: list(csv.DictReader(open(p, encoding="utf-8-sig"))); key = {r["item"]: r for r in read(argv[0]) if r["kind"] != "practice"}; old = {r["id"]: r for r in read(argv[1])}
    R = [{r["item"]: {"skylight": "pit"}.get(r["answer"], r["answer"]) for r in read(p) if r["answer"]} for p in argv[2:]]; out = dict(readers=[], pairs=[])
    for k, a in enumerate(R):
        s = lambda kinds, f: share([int(f(a[i])) for i, r in key.items() if r["kind"] in kinds and i in a]); pit = lambda v: v == "pit"
        by = {}
        for i, r in key.items():
            if r["kind"] == "pit" and i in a: by.setdefault(r["name"], []).append(pit(a[i]))
        one = [sum(v) / len(v) for v in by.values()]
        d = dict(reader=k + 1, answered=len(a), hit_rate_per_pit=dict(pits=len(one), share=round(sum(one) / len(one), 3), exact95=cp(sum(one), len(one))) if one else None, hit_rate_views=s(["pit"], pit),
                 false_alarm=s(["false", "repeat"], pit), false_alarm_never_seen_before=s(["false"], pit), false_alarm_survey_again=s(["repeat"], pit), cannot_tell=s(["pit", "false", "repeat"], lambda v: v == "unsure"),
                 verdict_on_new_detections={r["name"]: a[i] for i, r in key.items() if r["kind"] in ("new", "large") and i in a}, pits_missed=[(i, r["name"], a[i]) for i, r in key.items() if r["kind"] == "pit" and i in a and not pit(a[i])], called_pit=[(i, r["name"]) for i, r in key.items() if r["kind"] in ("false", "repeat") and i in a and pit(a[i])])
        if k == 0:
            w = {"impact crater": "crater", "boulder": "boulder"}; d["repeats_same_as_before"] = share([int(a[i] == w.get(old[r["name"]]["final_verdict"], "")) for i, r in key.items() if r["kind"] == "repeat" and i in a])
        out["readers"].append(d)
    for i in range(len(R)):
        for j in range(i + 1, len(R)):
            both = sorted(set(R[i]) & set(R[j]) & set(key)); x = [R[i][t] == "pit" for t in both]; y = [R[j][t] == "pit" for t in both]; rng = random.Random(1); b = []
            for _ in range(5000): q = [rng.randrange(len(both)) for _ in both]; b.append(kappa([x[t] for t in q], [y[t] for t in q]))
            b.sort(); out["pairs"].append(dict(readers=[i + 1, j + 1], pictures=len(both), same=round(sum(p == q for p, q in zip(x, y)) / len(both), 3), kappa=round(kappa(x, y), 3), kappa_boot95=[round(b[125], 3), round(b[4874], 3)]))
    print(json.dumps(out, indent=1))


if __name__ == "__main__": main(sys.argv[1:])
