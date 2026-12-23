FROM mambaorg/micromamba:2.0.5
COPY environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes
WORKDIR /tmp/motifscope
COPY R R
COPY run_pipeline.R .
COPY tests tests
COPY examples examples
CMD ["Rscript", "tests/report.R"]
