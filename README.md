# Transcript length and shared loci predict isoform translation scores in mouse muscle

Robin Gounder and Samuel Schmidt · Preprint · 24 December 2026

[Read the paper](article.pdf) · [Download the immutable release](https://github.com/Kohze/mouse-isoform-translation/releases/tag/preprint-2026-12-24-r2)

## Revision of 24 December 2026

Separated changes in locus-mean error from changes in within-locus error in the paired classification analysis (Figure U7). Supporting tables are in the revision folder.

[Previous edition](https://doi.org/10.5281/zenodo.25585069)

This repository contains the paper, its XeLaTeX source and the figures. The paper includes the affiliations, references and AI assistance disclosure. The reconstruction script and selected results are included. The script needs the external inputs listed in its header. External datasets and the complete analysis workflow are outside this manuscript package.

## Building the paper

Compile article.tex twice with XeLaTeX. The main font is Times New Roman. TeX Gyre Termes is the fallback where Times New Roman is unavailable. References are included in the source. Keep the figures directory alongside article.tex.

## Verifying this edition

Check the PDF and source archive against SHA256SUMS.txt in the release. To verify GitHub's signed release attestation, run the following command with GitHub CLI.

    gh release verify preprint-2026-12-24-r2 --repo Kohze/mouse-isoform-translation
