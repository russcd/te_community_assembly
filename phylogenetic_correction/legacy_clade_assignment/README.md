# Earlier, coarse clade assignment (superseded)
`extract_clades.R` assigns tips by the most recent common ancestor of two reference species per clade and writes `tip_clades.csv`. It yields only three
labels in practice (Fungi, Viridiplantae, OtherMetazoa) and leaves 178 tips unassigned. It is kept for completeness. The 11-label scheme used in the paper
is now reproduced by `../build_pgls_input.R`, which uses the same idea (reference species, MRCA, later labels overwrite earlier ones) with a refined,
ordered reference list.
