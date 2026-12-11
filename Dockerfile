FROM --platform=linux/amd64 mambaorg/micromamba:1.5.8

USER root
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

COPY --chmod=755 TattleTail_lite.py /opt/tattletail_lite/TattleTail_lite.py
COPY database_tailocin.fasta /opt/tattletail_lite/database_tailocin.fasta
COPY database_tailocin/ /opt/tattletail_lite/database_tailocin/

# Put the script on the PATH so it can be called by name
RUN ln -s /opt/tattletail_lite/TattleTail_lite.py /usr/local/bin/TattleTail_lite.py

USER $MAMBA_USER

RUN micromamba install -y -n base -c conda-forge -c bioconda \
        python=3.10.20 \
        biopython=1.87 \
        prodigal=2.6.3 \
        blast=2.17.0 \
        pandas \
    && micromamba clean --all --yes

ENV PATH=/opt/conda/bin:$PATH
ENV PYTHONNOUSERSITE=1

# Sanity check
RUN python --version \
    && python -c "import Bio, pandas; print(Bio.__version__, pandas.__version__)" \
    && prodigal -v \
    && blastp -version \
    && blastdbcmd -db /opt/tattletail_lite/database_tailocin/database_tailocin -info

CMD ["/bin/bash"]
