library(ape)
tr <- read.tree("otl_tree.nwk")
# assign each tip to one of ~10 major clades by MRCA membership
clades <- list(
  Mammalia   = c("Homo_sapiens","Mus_musculus"),
  Aves       = c("Gallus_gallus","Taeniopygia_guttata"),
  Actinopterygii = c("Danio_rerio","Oryzias_latipes"),
  OtherVertebrates = c("Xenopus_tropicalis","Anolis_carolinensis"),
  Insecta    = c("Drosophila_melanogaster","Apis_mellifera"),
  OtherMetazoa = c("Caenorhabditis_elegans","Nematostella_vectensis"),
  Fungi      = c("Saccharomyces_cerevisiae","Aspergillus_nidulans"),
  Viridiplantae = c("Arabidopsis_thaliana","Oryza_sativa"),
  Protists   = c("Plasmodium_falciparum","Dictyostelium_discoideum")
)
tip2clade <- setNames(rep(NA,Ntip(tr)), tr$tip.label)
for(nm in names(clades)){
  present <- intersect(clades[[nm]], tr$tip.label)
  if(length(present)>=2){
    node <- getMRCA(tr, present)
    desc <- extract.clade(tr, node)$tip.label
    tip2clade[desc] <- nm   # later clades overwrite; order matters
  }
}
write.csv(data.frame(tip=tr$tip.label, clade=tip2clade), "tip_clades.csv", row.names=FALSE)
