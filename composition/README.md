# composition: does the dominance-abundance relationship hold within each element class?
`within_superfamily.py` takes the class from the RepeatMasker classification (the part of `class_fam` before "/"), then for each class (LTR, LINE, DNA, SINE, RC = rolling-circle/Helitron) relates Gini of copy numbers to total copies. It prints Spearman rho, P and the slope per class (log in `results/composition_within_superfamily.log`) and draws `figures/within_superfamily`.
`python3 composition/within_superfamily.py`
