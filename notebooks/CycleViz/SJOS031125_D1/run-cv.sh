#!/bin/bash
# Developed for CycleViz 0.2.1

source ~/.zshrc
conda activate cycleviz

SAMPLE=SJOS031125_D1
CV_SRC=$HOME/software/CycleViz

CYCLES="../../../data/source/AmpliconArchitect/stjude/aa_workflow/SJOS031125_D1/SJOS031125_D1_amplicon1_cycles.txt"
GRAPH="../../../data/source/AmpliconArchitect/stjude/aa_workflow/SJOS031125_D1/SJOS031125_D1_amplicon1_graph.txt"
CYCLE=2

$CV_SRC/CycleViz.py --cycles_file $CYCLES --cycle $CYCLE --graph $GRAPH \
        --ref GRCh38 --figure_size_style small --outname $SAMPLE \
	--gene_highlight_list NTN1 DDIT3 GLI1 GAS7

