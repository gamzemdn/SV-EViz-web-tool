# Use official lightweight Python
FROM python:3.11-slim-bookworm

# Install system packages for Perl, C++ binaries, bioinformatics tools, and Plotly/Kaleido image export
RUN apt-get update && apt-get install -y \
    build-essential \
    zlib1g-dev \
    libbz2-dev \
    liblzma-dev \
    libcurl4-openssl-dev \
    libssl-dev \
    git \
    wget \
    perl \
    make \
    gcc \
    g++ \
    bcftools \
    samtools \
    tabix \
    bedtools \
    edlib-aligner \
    liblog-log4perl-perl \
    libmodule-build-perl \
    liblist-moreutils-perl \
    chromium \
    && rm -rf /var/lib/apt/lists/*

# Let Kaleido/Plotly find Chromium inside Docker
ENV CHROME_PATH=/usr/bin/chromium
ENV BROWSER_PATH=/usr/bin/chromium

# Tell Python to buffer output
ENV PYTHONUNBUFFERED=1

# Set working directory
WORKDIR /app

# Copy requirements first for better Docker cache
COPY requirements.txt .

# Dash Bio's legacy setup requires old setuptools. Build only its wheel there.
# Use setuptools with pyproject support for pywfa and pkg_resources for bwapy.
RUN python -m pip install --no-cache-dir "pip==24.3.1" "setuptools==75.8.0" "wheel==0.45.1" "Cython==3.0.12" \
    && python -m venv /tmp/dash-bio-build \
    && /tmp/dash-bio-build/bin/python -m pip install --no-cache-dir "setuptools==57.5.0" "wheel==0.45.1" \
    && /tmp/dash-bio-build/bin/python -m pip wheel --no-cache-dir --no-deps --no-build-isolation \
        --wheel-dir /tmp/dash-bio-wheels "$(grep '^dash-bio==' requirements.txt)" \
    && python -m pip install --no-cache-dir --no-build-isolation --timeout 300 --retries 10 \
        --find-links /tmp/dash-bio-wheels --only-binary=dash-bio -r requirements.txt \
    && python -m pip check \
    && python -c "import dash_bio, pywfa.align, truvari" \
    && rm -rf /tmp/dash-bio-build /tmp/dash-bio-wheels

# Copy all app files into container
COPY . .

# Make sure Perl scripts, compiled SURVIVOR binary, and SVanalyzer are built/executable
RUN find EvalSVcallers-master/scripts -name "*.pl" -exec chmod +x {} \;
RUN cd SURVIVOR/Debug && make clean && make && chmod +x SURVIVOR && cd ../..
RUN chmod +x SVanalyzer/scripts/* SVanalyzer/scripts/misc/*
RUN cd SVanalyzer && perl Build.PL && ./Build && ./Build install && cd ..

# Create persistent app folders
RUN mkdir -p uploaded_files \
    uploaded_files/survivor_output \
    uploaded_files/evalsvcallers_output \
    uploaded_files/truvari_output \
    uploaded_files/svbenchmark_output \
    uploaded_files/visualization_output \
    uploaded_files/metrics_output \
    uploaded_files/reference_files \
    uploaded_files/example_downloads

# Expose port
EXPOSE 8040

# The container is supervised by Docker and does not need a Gunicorn control socket.
CMD ["gunicorn", "--no-control-socket", "-b", "0.0.0.0:8040", "--workers", "2", "--threads", "4", "--timeout", "600", "app:server"]
