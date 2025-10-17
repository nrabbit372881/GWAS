FROM ubuntu:20.04
RUN apt-get update && apt-get install -y \
    build-essential \
    wget \
    bzip2 \
    zlib1g-dev \
    libncurses5-dev \
    libncursesw5-dev \
    libbz2-dev \
    liblzma-dev \
    xz-utils \
    curl \
    ca-certificates\
# install bwa 0.7.17
&& wget https://github.com/lh3/bwa/releases/download/v0.7.17/bwa-0.7.17.tar.bz2 \
&& tar -xjf bwa-0.7.17.tar.bz2 && cd bwa-0.7.17 && make \
&& ln -s /bwa-0.7.17/bwa /usr/local/bin/bwa \
&& rm -rf /var/lib/apt/lists/* bwa-0.7.17.tar.bz2

# install Samtools 1.9
RUN wget https://github.com/samtools/samtools/releases/download/1.9/samtools-1.9.tar.bz2 \
&& tar -xjf samtools-1.9.tar.bz2 \
&& cd samtools-1.9 \
&& ./configure --prefix=/usr/local \
&& make \
&& make install \
&& cd / \
&& rm -rf samtools-1.9 samtools-1.9.tar.bz2

#install annovar
#RUN wget http://www.openbioinformatics.org/annovar/download/0wgxR2rIVP/annovar.latest.tar.gz \
#&& tar -zxvf annovar.latest.tar.gz \
#&& rm annovar.latest.tar.gz \
#&& mv annovar /annovar \
#&& ln -s /annovar /usr/local/annovar    