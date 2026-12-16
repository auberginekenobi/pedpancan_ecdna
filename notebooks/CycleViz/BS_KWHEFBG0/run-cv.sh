#!/bin/bash
# Developed for CycleViz 0.2.1

source ~/.zshrc
conda activate cycleviz

SAMPLE=BS_KWHEFBG0
CV_SRC=$HOME/software/CycleViz

CYCLES="../../../data/source/AmpliconArchitect/CBTN-X01/CBTN-X01-rename/PT_BQAR0KHK/BS_KWHEFBG0/PT_BQAR0KHK-BS_KWHEFBG0_amplicon5_cycles.txt"
GRAPH="../../../data/source/AmpliconArchitect/CBTN-X01/CBTN-X01-rename/PT_BQAR0KHK/BS_KWHEFBG0/PT_BQAR0KHK-BS_KWHEFBG0_amplicon5_graph.txt"
CYCLE=1

$CV_SRC/CycleViz.py --cycles_file $CYCLES --cycle $CYCLE --graph $GRAPH \
        --ref GRCh38 --figure_size_style small --outname $SAMPLE \
	--gene_highlight_list NTN1

