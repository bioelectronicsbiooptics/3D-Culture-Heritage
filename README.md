# 3D-Culture-Heritage
Code accompanying a manuscript in preparation (not yet published; title, authors and journal to be added upon publication).

## Contents

MATLAB code for encoding 3D models of cultural-heritage objects (ASCII STL files, e.g. Jikji, Seokgatap, Venus de Milo, Statue of Liberty, Leaning Tower of Pisa, Golden Gate Bridge, Tripitaka Koreana) into DNA oligonucleotides and for decoding paired-end FASTQ reads back into STL files.

```
3D DTL Encoding/   STL -> DNA sequences (3D DTL Encode.m, primerSelect.m, genkey.m, cCal.m; input models in stl_ASCII/)
3D DTL Decoding/   FASTQ -> reconstructed STL (3D DTL Decode.m, Single Decoding Time.m; helper functions in Fastq Function2/; reference models in STL file/)
```

## Usage

1. Open `3D DTL Decoding/3D DTL Decode.m` in MATLAB and set `filename` (e.g. `'Jikji6'`) and the paired-end FASTQ file names (`R1`/`R2`).
2. Keep `Fastq Function2/` on the MATLAB path (the script calls `addpath('Fastq Function2')`).
3. Run the script. Sequencing data are not included in this repository.

## Citation

A citation will be added once the manuscript is published. *(To be updated upon publication.)*
