ARG BASE_IMAGE=openmodelica/openmodelica@sha256:ac9a0223e69b8055d444b42f58ccb9680342b56848c68b81385bf83d7c0ba824
FROM ${BASE_IMAGE}
USER root
RUN apt-get update && apt-get install -y --no-install-recommends python3 python3-numpy python3-scipy python3-sympy && rm -rf /var/lib/apt/lists/*
RUN useradd --create-home --user-group --uid 10001 --shell /bin/bash sollab
COPY runtime/install.mos runtime/run.sh /opt/sollab/
ENV HOME=/home/sollab
ENV OPENMODELICALIBRARY=/home/sollab/.openmodelica/libraries
USER sollab
WORKDIR /home/sollab
RUN omc --version && omc --version | grep -E '(^|[^0-9])1\.27\.1([^0-9]|$)' && /bin/bash -o pipefail -c 'omc /opt/sollab/install.mos | tee /home/sollab/msl-install.log'
ENTRYPOINT ["/bin/bash", "/opt/sollab/run.sh"]
