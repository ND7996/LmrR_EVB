# Reproducible image for the LmrR_EVB analysis + QM notebooks.
# Build:  docker build -f env/Dockerfile -t lmrr-evb .
# Run:    docker run --rm -p 8888:8888 -v "$PWD":/work lmrr-evb
#
# This covers the QM/charge-derivation side only. Q (qprep5/qdyn5/qfep5) and
# Qtools are not installed here -- EVB production runs on the cluster.
FROM condaforge/miniforge3:latest

SHELL ["/bin/bash", "-lc"]
WORKDIR /work

COPY environment.yml requirements-pip.txt /tmp/env/
RUN mamba env create -f /tmp/env/environment.yml \
 && mamba clean -afy

ENV PATH=/opt/conda/envs/lmrr-evb/bin:$PATH
EXPOSE 8888
CMD ["jupyter", "lab", "--ip=0.0.0.0", "--port=8888", "--no-browser", "--allow-root"]
