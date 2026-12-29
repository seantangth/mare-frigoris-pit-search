# LROC NAC preprocessing: ISIS + the scripts in this folder. Linux x86-64.
#
#   docker build --platform linux/amd64 -t nac-preprocess .
#   docker run --rm -v /big/isisdata:/data/isisdata -v /big/out:/out nac-preprocess \
#       M181545193RE --check-point=-56.9323,13.0184
#
# ISIS data is NOT baked into the image; it is fetched into $ISISDATA when the
# container starts (see fetch_isis_data.sh). Mount a volume there to keep it.
#
# This file has not been built yet. Nothing in it is specific to any hosting service.
FROM --platform=linux/amd64 condaforge/miniforge3:26.9.4-2

ENV ISIS_ENV=/opt/isis \
    ISISDATA=/data/isisdata \
    ISIS_DATA_MODE=full \
    NAC_WORKDIR=/work \
    NAC_OUTDIR=/out

COPY environment.yml /opt/preprocess/environment.yml
RUN conda config --system --set channel_priority flexible \
    && conda env create -q -p "${ISIS_ENV}" -f /opt/preprocess/environment.yml \
    && conda clean -afy

COPY nac_preprocess.py tile_geotiff.py test_nac_preprocess.py fetch_isis_data.sh run_in_container.sh /opt/preprocess/
RUN chmod +x /opt/preprocess/fetch_isis_data.sh /opt/preprocess/run_in_container.sh \
    && mkdir -p /work /out /data/isisdata

WORKDIR /work
ENTRYPOINT ["/opt/preprocess/run_in_container.sh"]
CMD ["--help"]
