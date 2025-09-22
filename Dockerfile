# Utilizza l'immagine ufficiale di Ubuntu 22.04 come base
FROM ubuntu:22.04

# Imposta variabili d'ambiente per l'installazione di R
ENV DEBIAN_FRONTEND=noninteractive
ENV R_VERSION=4.3.2

# Installa le dipendenze di sistema necessarie per R e altri tool
RUN apt-get update && apt-get install -y --no-install-recommends \
    software-properties-common \
    dirmngr \
    ca-certificates \
    gnupg2 \
    curl \
    libxml2-dev \
    libcurl4-openssl-dev \
    libssl-dev \
    libfontconfig1-dev \
    libcairo2-dev \
    libgit2-dev \
    zlib1g-dev \
    apt-utils \
    tzdata \
    pandoc \
    python3 \
    python3-pip \
    && rm -rf /var/lib/apt/lists/*

# Installa Node.js LTS (18.x) + npm aggiornato
RUN curl -fsSL https://deb.nodesource.com/setup_20.x | bash - && \
    apt-get update && apt-get install -y nodejs && \
    apt-get clean && rm -rf /var/lib/apt/lists/*


# Aggiungi il repository CRAN di R
RUN gpg --keyserver keyserver.ubuntu.com --recv-key E298A3A825C0D65DFD57CBB651716619E084DAB9 && \
    gpg --export E298A3A825C0D65DFD57CBB651716619E084DAB9 > /usr/share/keyrings/r-project.gpg && \
    echo "deb [signed-by=/usr/share/keyrings/r-project.gpg] https://cloud.r-project.org/bin/linux/ubuntu jammy-cran40/" | tee /etc/apt/sources.list.d/r-project.list

# Installa R
RUN apt-get update && apt-get install -y --no-install-recommends \
    r-base=${R_VERSION}-1.2204.0 \
    r-base-dev=${R_VERSION}-1.2204.0 \
    r-recommended=${R_VERSION}-1.2204.0 \
    && apt-get clean && rm -rf /var/lib/apt/lists/*

# Installa JupyterLab
RUN pip3 install jupyterlab

# Installa il kernel di R in modo che sia visibile in JupyterLab
RUN R -e "install.packages('IRkernel', repos = 'https://cran.r-project.org')" && \
    R -e "IRkernel::installspec()"

RUN R -e "install.packages(c('rmarkdown','knitr'), repos='https://cloud.r-project.org')"

# Installa BiocManager e pacchetti Bioconductor
RUN R -e 'install.packages(c("BiocManager", "pheatmap"), repos="https://cran.rstudio.com"); \
    options(repos = BiocManager::repositories()); \
    BiocManager::install(c("DESeq2", "edgeR", "sva", "GEOquery", "BiocGenerics", "BiocFileCache", "AnnotationHub", "GenomicFeatures", "txdbmaker", "reshape2"), force=TRUE, ask=FALSE)'

# Imposta la directory di lavoro
WORKDIR /app

# Copia il tuo script di analisi nel container
COPY . /app

# Avvia JupyterLab all’avvio del container
CMD ["bash", "-c", "jupyter trust /app/*.ipynb && jupyter lab \
  --ip=0.0.0.0 --port=8888 --no-browser --allow-root \
  --ServerApp.allow_origin=* \
  --ServerApp.token='' \
  --ServerApp.trust_xheaders=True \
  --ServerApp.websocket_ping_interval=30000 \
  --ServerApp.websocket_ping_timeout=30000"]