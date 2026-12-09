# lasco (R package + Python extractor) in one image (R, Python, htslib tools). Built by .github/workflows/container.yaml and pushed to
# ghcr.io/<owner>/lasco:<tag>. Apptainer / Singularity users: apptainer pull docker://ghcr.io/<owner>/lasco:<tag>
#   apptainer exec lasco_<tag>.sif lasco run --help
#   apptainer exec lasco_<tag>.sif call_scn.R --help
#   apptainer exec lasco_<tag>.sif plot_cells.R --help
# Phasing tools (Clair3, longphase) are not included; use their own images (see vignette "lasco-inputs").
FROM mambaorg/micromamba:1.5.10

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes

ARG MAMBA_DOCKERFILE_ACTIVATE=1
COPY --chown=$MAMBA_USER:$MAMBA_USER . /tmp/lasco
RUN pip install --no-deps --no-cache-dir /tmp/lasco/python \
 && R CMD INSTALL --no-docs --no-multiarch /tmp/lasco \
 && install -m 0755 /tmp/lasco/inst/scripts/call_scn.R /opt/conda/bin/call_scn.R \
 && install -m 0755 /tmp/lasco/inst/scripts/plot_cells.R /opt/conda/bin/plot_cells.R \
 && rm -rf /tmp/lasco \
 && lasco --version \
 && Rscript -e 'library(lasco); cat(as.character(packageVersion("lasco")), "\n")'

# apptainer exec does not run the micromamba entrypoint: put the environment on the PATH directly
ENV PATH=/opt/conda/bin:$PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh"]
CMD ["bash"]
