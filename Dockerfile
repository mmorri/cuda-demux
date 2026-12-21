FROM nvidia/cuda:13.0.1-devel-ubuntu24.04@sha256:7d2f6a8c2071d911524f95061a0db363e24d27aa51ec831fcccf9e76eb72bc92

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
        cmake \
        ninja-build \
        libtinyxml2-dev \
        zlib1g-dev \
        libdeflate-dev \
        libomp-dev \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /src
COPY CMakeLists.txt LICENSE ./
COPY include ./include
COPY src ./src
COPY tests ./tests

ARG CUDA_ARCH=86
RUN cmake -S . -B build -G Ninja \
        -DCMAKE_BUILD_TYPE=Release \
        -DBUILD_TESTING=ON \
        -DCMAKE_CUDA_ARCHITECTURES=${CUDA_ARCH} \
    && cmake --build build -j \
    && ctest --test-dir build --output-on-failure

ENV PATH=/src/build:${PATH}
WORKDIR /work

# Drop root for the runtime stage (add the user to video/render groups at
# `docker run` time if GPU device nodes require it).
RUN useradd -m -u 10001 demux && chown demux:demux /work
USER demux

ENTRYPOINT ["cuda-demux"]
