FROM python:3.10-slim

LABEL org.opencontainers.image.title="NeoPipe-WES-RNA MHCflurry & Python Environment"
LABEL org.opencontainers.image.authors="Devprakash D"

RUN apt-get update && apt-get install -y --no-install-recommends \\
    build-essential zlib1g-dev libbz2-dev liblzma-dev \\
    && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir \\
    pysam==0.22.1 \\
    mhcflurry==2.1.4 \\
    && mhcflurry-downloads fetch models_class1_presentation
