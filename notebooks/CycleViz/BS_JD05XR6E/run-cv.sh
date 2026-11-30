#!/bin/bash
# Developed for CycleViz 0.2.1

source ~/.zshrc
conda activate cycleviz

SAMPLE=BS_JD05XR6E
CV_SRC=$HOME/software/CycleViz

CYCLES="../../../data/source/AmpliconArchitect/pnoc/diffuse-midline-glioma-H3K27M-mutant-WHO-grade-IV/PT_DMAF1J4A/BS_JD05XR6E/BS_JD05XR6E_amplicon1_cycles.txt"
GRAPH="../../../data/source/AmpliconArchitect/pnoc/diffuse-midline-glioma-H3K27M-mutant-WHO-grade-IV/PT_DMAF1J4A/BS_JD05XR6E/BS_JD05XR6E_amplicon1_graph.txt"
CYCLE=2

$CV_SRC/CycleViz.py --cycles_file $CYCLES --cycle $CYCLE --graph $GRAPH \
        --ref GRCh38 --figure_size_style small --outname $SAMPLE \
	--gene_highlight_list NTN1

