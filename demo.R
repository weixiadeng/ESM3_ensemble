source("functions.R")

#############################################################################
# Select the reference conformer from NMR Ensemble
pdb <- read.pdb("data/2M6L.pdb", multi = F)
pdb.multi <- read.pdb("data/2M6L.pdb", multi = T)
chain.id <- unique(pdb$atom$chain)
# Select alpha-C index
ca.ind <- atom.select(pdb.multi, string = "calpha")
# Pairwise rmsd alpha-C
dmat <- rmsd(a = pdb.multi, a.ind = ca.ind$xyz, fit = FALSE, ncore = 1)
# Index of the reference conformer
ref.frame <- apply(dmat, 1, sum) %>% which.min()
# Save the select reference PDB from NMR Ensemble
# File name: 2M6L_A_frame_12.pdb
fn <- paste("data/2M6L_", chain.id, "_frame_", ref.frame, ".pdb", sep = "")
write.pdb(pdb = pdb, xyz = pdb.multi$xyz[ref.frame,], file = fn)
#############################################################################
# WPCA for ESM3 Generated Ensemble
# Read the select reference PDB from NMR Ensemble
ref.pdb <- read.pdb("data/2M6L_A_frame_12.pdb")
ref <- pdbseq(ref.pdb) %>% unname() %>% paste(collapse = "") %>% AAStringSet()
# Set reference PDB file path for TM-align
names(ref) <- "data/2M6L_A_frame_12.pdb"
# Read the inverse-Fold sequence
fa <- readAAStringSet("data/2M6L_IF_seq_100_temp_0.5.fasta")
# Set ESM3 PDB files path for TM-align
names(fa) <- paste("data/2M6L_esm3_100_temp_0.5_pdbs/",
                   names(fa), ".pdb", sep = "")
# Query is all ESM3 predicted pdbs in path "data/2M6L_esm3_100_temp_0.5_pdbs/"
# Target is the reference pdb "data/2M6L_A_frame_12.pdb"
# WPCA for ESM3 predicted ensemble based on the reference 2M6L_A_frame_12.pdb
# tmalign.path is the file path of compiled executable of
# TMalign.cpp from https://zhanggroup.org/TM-align/
esm.wpca <- wpca.esm(ref = ref, fa = fa, tmalign.path = "TMalign")
#############################################################################
# WPCA for NMR Ensemble
# wpca.nmr input is NMR multi-model PDB file
# It automatically finds the reference conformer and perform WPCA based on it
nmr.wpca <- wpca.nmr(nmr.pdb = "data/2M6L.pdb", tmalign.path = "TMalign")
#############################################################################
# Plot the absolute value of eigenvector dot product for wpca of NMR vs ESM3
# First 3 PCs of NMR vs first 6 PCs of ESM3
plot.nmr.esm(nmr.wpca = nmr.wpca, esm.wpca = esm.wpca,
             nmr.pc = 3, esm.pc = 6)
#############################################################################
# Save a multi-frame pdb file shows the trajectory of selected reference
# conformer's alpha-C atomic displacements along a chosen PC from WPCA
ref.pdb <- read.pdb("data/2M6L_A_frame_12.pdb")
ca.ind <- atom.select(ref.pdb, "calpha")
# Save reference pdb alpha-C to a temp pdb file
ref.pdb.ca <- trim.pdb(ref.pdb, ca.ind)
ref.pdb.ca.fn <- paste(tempdir(), "/temp_ca.pdb", sep = "")
write.pdb(ref.pdb.ca, ref.pdb.ca.fn)
# Make reference pdb's motion on PC1 of ESM3
pc <- 1
pc.esm <- list(U = esm.wpca$rotation, L = (esm.wpca$sdev)^2)
# Find the magnitude of motion on PC1 by limiting the neighboring alpha-C
# distances change +/- 10% of the original distances in reference pdb
pc.esm.mag <- find.mag(pca = pc.esm, pc = pc, mag = 0, step = 0.01,
                       threshold = 0.1, pdb = ref.pdb.ca.fn)
# The motion save in esm_pc1.pdb can be played as movie using PyMol
mktrj.pca.v2(pca = pc.esm, pc = pc, mag = pc.esm.mag,
             step = pc.esm.mag/6, pdb = ref.pdb.ca,
             file = "results/esm_pc1.pdb")
# Use mktrj.pca.v3 to save only 3 states (+, - and the reference)
# mktrj.pca.v3(pca = pc.esm, pc = 1, mag = pc.esm.mag,
#              pdb = ref.pdb.ca, file = "results/esm_pc1.pdb")

# Make reference pdb's motion on PC1 of NMR
pc.nmr <- list(U = nmr.wpca$rotation, L = (nmr.wpca$sdev)^2)
# Find the magnitude of motion on PC1 by limiting the neighboring alpha-C
# distances change +/- 10% of the original distances in reference pdb
pc.nmr.mag <- find.mag(pca = pc.nmr, pc = pc, mag = 0, step = 0.01,
                       threshold = 0.1, pdb = ref.pdb.ca.fn)
# The motion save in nmr_pc1.pdb can be played as movie using PyMol 
mktrj.pca.v2(pca = pc.nmr, pc = pc, mag = pc.nmr.mag,
             step = pc.nmr.mag/6, pdb = ref.pdb.ca,
             file = "results/nmr_pc1.pdb")
# Use mktrj.pca.v3 to save only 3 states (+, - and the reference)
# mktrj.pca.v3(pca = pc.nmr, pc = 1, mag = pc.nmr.mag,
#              pdb = ref.pdb.ca, file = "results/nmr_pc1.pdb")

