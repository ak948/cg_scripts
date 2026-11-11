from ete3 import Tree

# INPUT FILES
tree_file = "all.bionj.asc.newick"  # or desc version
out_file = "genome_order.txt"
root_name = "MT723942"

# LOAD TREE
t = Tree(tree_file, format=1)

# ROOT TREE AT SPECIFIED GENOME
root_node = t&root_name
t.set_outgroup(root_node)

# OPTIONAL: ladderize for nicer ordering (keeps similar clades together)
t.ladderize()

# GET ORDERED LEAF NAMES
ordered_leaves = [leaf.name for leaf in t.iter_leaves()]

# WRITE OUTPUT
with open(out_file, "w") as f:
    for name in ordered_leaves:
        f.write(name + "\n")

print(f"Saved {len(ordered_leaves)} genomes to {out_file}")
