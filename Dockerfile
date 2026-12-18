FROM ubuntu:22.04

# Avoid interactive prompts during package installation
ENV DEBIAN_FRONTEND=noninteractive

# Install build dependencies
# - gfortran        : Fortran compiler (all modes)
# - openmpi-bin     : mpirun/mpiexec (MPI, Hybrid)
# - libopenmpi-dev  : mpif90 wrapper and MPI headers (MPI, Hybrid)
# - make            : build tool
RUN apt-get update && apt-get install -y \
    gfortran \
    openmpi-bin \
    libopenmpi-dev \
    make \
    && rm -rf /var/lib/apt/lists/*

# Build arguments
# PARA: (empty, default = serial) | OpenMP | MPI | Hybrid
# MODE: release (default) | debug
ARG PARA=
ARG MODE=release

# Set working directory
WORKDIR /work

# Copy source code and makefiles
COPY src/ ./src/
COPY make/ ./make/

# Build
# The makefile uses mpif90 for MPI and Hybrid and outputs the executable to ../msg123
# relative to the make directory, which resolves to /work/msg123.
WORKDIR /work/make
RUN make COMPILER=gfortran PARA=${PARA} MODE=${MODE}

# Install the executable to PATH so it can be called from any working directory
RUN ls -la /work/msg123 && mv /work/msg123 /usr/local/bin/msg123 && chmod +x /usr/local/bin/msg123

# Default working directory for the user
WORKDIR /work

# Default command
CMD ["msg123"]
