import sys
from Bio import Phylo
t = Phylo.read(sys.argv[1], "newick")
t.root_with_outgroup(sys.argv[2])
Phylo.write(t, sys.argv[3], "newick")
