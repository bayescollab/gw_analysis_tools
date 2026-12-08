FROM ghcr.io/bayescollab/bayesship:release

# Install GWAT
WORKDIR /opt/gw_analysis_tools
COPY . .
WORKDIR /opt/gw_analysis_tools/build
RUN rm -rf * && cmake -DCMAKE_INSTALL_PREFIX=/usr/local ../
RUN make -j 4 && make install 
# Cleanup
WORKDIR /opt
RUN rm -rf /opt/gw_analysis_tools
