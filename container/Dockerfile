FROM mambaorg/micromamba:1.5.10

LABEL org.opencontainers.image.title="capture-qc" \
      org.opencontainers.image.description="Hybrid-capture QC with UMI duplex consensus (Twist-style report)"

COPY --chown=$MAMBA_USER:$MAMBA_USER container/environment.yaml /tmp/environment.yaml
RUN micromamba install -y -n base -f /tmp/environment.yaml && \
    micromamba clean --all --force-pkgs-dirs --yes && rm -rf /opt/conda/pkgs

USER root
COPY workflow /opt/capture-qc/workflow
COPY config /opt/capture-qc/config
COPY bin/umiqc /usr/local/bin/umiqc
RUN chmod 755 /usr/local/bin/umiqc && chmod -R a+rX /opt/capture-qc

# make the conda env active for `docker run`, `singularity exec` and `singularity run`
ENV PATH=/opt/conda/bin:$PATH \
    LC_ALL=C.UTF-8 LANG=C.UTF-8 \
    XDG_CACHE_HOME=/tmp/.cache
USER $MAMBA_USER
WORKDIR /data
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "umiqc"]
CMD ["--help"]
