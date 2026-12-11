library(tidyverse)
library(bio3d)
library(Biostrings)
library(WCluster)
library(MASS)
library(corrplot)
library(reshape2)

###############################################################################
# Must include all four arguments
mktrj.pca.mag <- function(pca=NULL,   # pca data structure
                          pc=NULL,    # which PC to move along
                          mag=NULL,   # magnification factor
                          pdb=NULL    # reference pdb object, NOT pdb file name
                          ){
  nstep <- mag
  zcoor  <- cbind(sqrt(pca$L[pc])) %*% nstep
  
  scor  <- function(x,u,m) { return(x*u+m) }
  plus  <- sapply(c(zcoor), scor, u=pca$U[,pc], m=colMeans(pdb$xyz))
  minus <- sapply(c(-zcoor), scor, u=pca$U[,pc], m=colMeans(pdb$xyz))
  
  coor  <- cbind(plus[,rev(1:ncol(plus))],
                 colMeans(pdb$xyz),
                 minus)
  coor <- as.xyz(t(coor))
  
  # write.pdb(xyz=coor, file=file, pdb=pdb, ...)
  # return a pdb object instead of writing a pdb file to disk to avoid I/O
  pdb_multi <- as.pdb(pdb = pdb, xyz = coor, verbose = F)
  invisible(coor)
  return(pdb_multi)
}

# calculate neighboring calpha distance
ca.dist <- function(xyz # xyz 1-row vector of pdb coor from pdb object
                    ){
  m <- matrix(xyz, ncol = 3, byrow = T)
  d <- sqrt(diff(m[,1])^2 + diff(m[,2])^2 + diff(m[,3])^2)
  return(d)
}

# Update to avoid disk I/O
find.mag <- function(pca = NULL, # a PCA object
                     pc = NULL,
                     mag = 0, # starting mag, value >= 0
                     threshold = NULL, # two adjacent calpha distance 
                     # fluctuations, value between (0, 1)
                     step = 0.01, # how much mag added in each iteration
                     pdb = NULL, # calpha of the reference PDB file in pdb format
                     savetrj = FALSE, # if want to save the trj pdb with 
                     # auto found mag
                     output = NULL # save trj pdb file name
                     ){
  pdb <- read.pdb(pdb)
  ref <- ca.dist(pdb$xyz[1,])
  upper <- ref * (1+threshold)
  lower <- ref * (1-threshold)
  
  tmppdb <- mktrj.pca.mag(pca = pca, pc = pc, mag = mag, pdb = pdb)
  
  # iterate to find mag based on limit of two C-alpha distance
  if (all(pdb$xyz[1,] == tmppdb$xyz[2,])){
    ind <- TRUE
    while(ind){
      tmppdb <- mktrj.pca.mag(pca = pca, pc = pc, mag = mag, pdb = pdb)
      plus <- ca.dist(tmppdb$xyz[1,])
      minus <- ca.dist(tmppdb$xyz[3,])
      
      a <- all(plus <= upper & plus >= lower)
      b <- all(minus <= upper & minus >= lower)
      
      if (all(c(a, b))){
        mag <- mag + step
      } else {ind <- FALSE}
    }
  } else {
    warning("PDB Mismatch")
  }
  
  # save trj pdb with mag
  if (savetrj){
    write.pdb(tmppdb, file = output)
  }
  return(mag)
}

###############################################################################
# Make multi-frames movie based exactly on Reference PDB coor
mktrj.pca.v2 <- function(pca=NULL,   # pca data structure
                         pc=1,       # which pc to move along
                         mag=1,      # magnification factor
                         step=0.125, # step size
                         file=NULL,  # output pdb file
                         pdb=NULL,   # reference pdb object
                         rock=TRUE,
                         ... ){     # args for write.pdb
  
  ## make a trjactory of atomic displacments along a given pc
  if(!inherits(pca, "pca")) {
    # stop("input should be a list object of class 'pca' (from 'pca.xyz')")
    warning("input should be a list object of class 'pca' (from 'pca.xyz')")
  }
  
  if(is.null(file))
    file <- paste("pc_", pc, ".pdb", sep="")
  
  if(!is.null(pdb)) {
    if(is.pdbs(pdb)) 
      pdb <- pdbs2pdb(pdb, inds=1, rm.gaps=TRUE)[[1]] 
    if(!is.pdb(pdb)) {
      warning("Unrecognized 'pdb' object. Ignored")
      pdb <- NULL
    }
  }
  
  nstep <- c(seq(step, to=mag, by=step))
  zcoor  <- cbind(sqrt(pca$L[pc])) %*% nstep
  
  scor  <- function(x,u,m) { return(x*u+m) }
  plus  <- sapply(c(zcoor), scor, u=pca$U[,pc], m=colMeans(pdb$xyz))
  minus <- sapply(c(-zcoor), scor, u=pca$U[,pc], m=colMeans(pdb$xyz))
  
  if(rock) {
    coor  <- cbind(colMeans(pdb$xyz),
                   plus,  plus[,rev(1:ncol(plus))],
                   colMeans(pdb$xyz),
                   minus, minus[,rev(1:ncol(minus))])
  }
  else {
    coor  <- cbind(plus[,rev(1:ncol(plus))],
                   colMeans(pdb$xyz),
                   minus)
  }
  coor <- as.xyz(t(coor))
  write.pdb(xyz=coor, file=file, pdb=pdb, ...)
  invisible(coor)
}

###############################################################################
# Make only plus and minus and natural total 3 frames
mktrj.pca.v3 <- function(pca=NULL,   # pca data structure
                         pc=1,       # which pc to move along
                         mag=1,      # magnification factor
                         file=NULL,  # output pdb file
                         pdb=NULL,   # reference pdb object
                         flip=F,     # flip the phase of motion
                         ... ){      # args for write.pdb
  ## make a trjactory of atomic displacments along a given pc
  if(!inherits(pca, "pca")) {
    warning("input should be a list object of class 'pca' (from 'pca.xyz')")
  }
  
  if(is.null(file))
    file <- paste("pc_", pc, ".pdb", sep="")
  
  if(!is.null(pdb)) {
    if(is.pdbs(pdb)) 
      pdb <- pdbs2pdb(pdb, inds=1, rm.gaps=TRUE)[[1]] 
    if(!is.pdb(pdb)) {
      warning("Unrecognized 'pdb' object. Ignored")
      pdb <- NULL
    }
  }
  
  nstep <- mag
  zcoor  <- cbind(sqrt(pca$L[pc])) %*% nstep
  
  scor  <- function(x,u,m) { return(x*u+m) }
  plus  <- sapply(c(zcoor), scor, u=pca$U[,pc], m=colMeans(pdb$xyz))
  minus <- sapply(c(-zcoor), scor, u=pca$U[,pc], m=colMeans(pdb$xyz))
  
  coor  <- cbind(plus[,rev(1:ncol(plus))],
                 colMeans(pdb$xyz),
                 minus)
  
  if (!flip){
    coor  <- cbind(plus[,rev(1:ncol(plus))],
                   colMeans(pdb$xyz),
                   minus)
  } else {
    coor  <- cbind(minus,
                   colMeans(pdb$xyz),
                   plus[,rev(1:ncol(plus))])
  }
  
  coor <- as.xyz(t(coor))
  
  write.pdb(xyz=coor, file=file, pdb=pdb, ...)
  invisible(coor)
}

###############################################################################
tmalign <- function(ref, # One target reference sequence as AAStringSet object
                    # names(ref) must set to the Reference PDB file path
                    fa,  # Query sequences (no gap MSA) as AAStringSet object
                    # names(fa) must set to Target PDB files path
                    tmalign.d = 3,
                    tmalign.path = "TMalign" # path of TMalign
                    ){
  # Set tmalign tmp dir
  tm.tmp.dir <- paste(tempdir(), "/TM_tmp/", sep = "")
  # Check if the folder exists, if not, create it
  if (!dir.exists(tm.tmp.dir)) {
    dir.create(tm.tmp.dir)
  }
  # Set tmalign raw output path
  tm.sup.fn <- paste(tm.tmp.dir, "TM_sup", sep = "")
  temp.aln.fn <- paste(tempdir(), "/tmalign_stick_tmp.txt", sep = "")
  if (file.exists(temp.aln.fn)){
    file.remove(temp.aln.fn)
  }
  
  d.list <- list()
  for (i in 1:length(fa)){
    # Save stick to the alignment specified in 'tmalign_stick_tmp.txt'
    if (width(ref) != width(fa[i])){
      warning("Query sequence length != Reference sequence length")
    }
    aln <- c(ref, fa[i])
    writeXStringSet(aln, temp.aln.fn, width = 2048)
    # Run TMalign
    n <- paste(tmalign.path, " ", names(aln)[1], " ", names(aln)[2], " -d ",
               tmalign.d, " -I ", temp.aln.fn, " -o ", tm.sup.fn,
               " > /dev/null", sep = "")
    system(n)
    # Process TM superposition file and save as PDB
    tm.sup.raw <- readLines(tm.sup.fn)
    idx <- grepl("ATOM", tm.sup.raw, fixed = T) %>% which()
    # Reference PDB (pdb1)
    pdb1.txt <- tm.sup.raw[idx[1:which(diff(idx) != 1)]]
    pdb1.fn <- paste(tm.tmp.dir, "pdb1.pdb", sep = "")
    writeLines(pdb1.txt, pdb1.fn)
    # Target PDB (pdb2)
    pdb2.txt <- tm.sup.raw[idx[(which(diff(idx) != 1)+1):length(idx)]]
    pdb2.fn <- paste(tm.tmp.dir, "pdb2.pdb", sep = "")
    writeLines(pdb2.txt, pdb2.fn)
    # Read PDBs
    pdb1 <- read.pdb(pdb1.fn)
    pdb2 <- read.pdb(pdb2.fn)
    # Check spited PDB1 and PDB2 from TM_sup are same length
    if (length(pdbseq(pdb1)) != length(pdbseq(pdb2))){
      warning("Reference PDB Length != Target PDB Length")
    }
    # Check if TM-aligned SUP pdbs match the original pdb file
    ref.pdb.seq <- read.pdb(names(aln)[1]) %>% pdbseq()
    if (!all(ref.pdb.seq == pdbseq(pdb1))){
      warning("TM_SUP_pdb1 Sequence mismatch the reference PDB sequence")
    }
    target.pdb.seq <- read.pdb(names(aln)[2]) %>% pdbseq()
    if (!all(target.pdb.seq == pdbseq(pdb2))){
      warning("TM_SUP_pdb2 Sequence mismatch the target PDB sequence")
    }
    # Compute AA distance between pdb1 and pdb2
    d.list[[i]] <- (as.numeric(pdb1$xyz) - as.numeric(pdb2$xyz))^2 %>%
      matrix(ncol = 3, byrow = T) %>% rowSums() %>% sqrt()
    # Remove tmp files for next iteration
    if (file.exists(temp.aln.fn)){
      file.remove(temp.aln.fn)
    }
    if (length(list.files(tm.tmp.dir)) != 0){
      file.remove(list.files(tm.tmp.dir, full.names = T))
    }
  }
  d.mat <- do.call(rbind, d.list)
  return(d.mat)
}

gamma.entropy <- function(x){
  fit.mass <- fitdistr(x, densfun = "gamma")
  alpha <- fit.mass$estimate[1]
  beta <- fit.mass$estimate[2]
  # https://statproofbook.github.io/P/gam-dent.html
  entropy <- alpha + lgamma(alpha) + (1-alpha)*digamma(alpha) - log(beta)
  return(entropy)
}

cal.weight.gamma <- function(d.mat){
  S <- apply(d.mat, MARGIN = 2, gamma.entropy)
  w <- rep(exp(-S), each = 3)
  return(w)
}
###############################################################################
wpca.esm <- function(ref, # One target reference sequence as AAStringSet object
                     # names(ref) must set to the Reference PDB file path
                     fa,  # Query sequences (no gap MSA) as AAStringSet object
                     # names(fa) must set to Target PDB files path
                     tmalign.d = 3,
                     tmalign.path = "TMalign" # path of TMalign
                     ){
  # Get residue-wise distance matrix from TM-align
  # Query is all non-reference pdbs in fa
  # Target is the reference pdb in ref
  d.mat <- tmalign(ref = ref, fa = fa,
                   tmalign.d = tmalign.d, tmalign.path = tmalign.path)
  # Merge reference pdb and other conformers in a single MSA with no indel
  fa <- c(ref, fa)
  temp.fa.fn <- paste(tempdir(), "/pca_aln.fa", sep = "")
  writeXStringSet(fa, temp.fa.fn, width = 2048)
  # Unaligned, raw alpha-C coordinates are stored in pdbs$xyz
  pdbs <- read.fasta(temp.fa.fn) %>% read.fasta.pdb()
  # Coordinate superposition with the Kabsch algorithm
  # Superpose all other conformers to the reference pdb
  xyz <- pdbfit(pdbs)
  gaps.pos <- gap.inspect(pdbs$xyz)
  # Input matrix for WPCA 
  xyz <- xyz[,gaps.pos$f.inds]
  # Calculate weight using residue-wise distance matrix from TM-align 
  w <- cal.weight.gamma(d.mat)
  wpca <- Wpca(xyz, wcol = w, corr = T)
  return(wpca)
}
###############################################################################
wpca.nmr <- function(nmr.pdb, # NMR ensemble file name 
                              # a single multi-model PDB file
                     tmalign.d = 3,
                     tmalign.path = "TMalign" # path of TMalign
                     ){
  pdb <- read.pdb(nmr.pdb, multi = F)
  pdb.multi <- read.pdb(nmr.pdb, multi = T)
  # Number of conformer in NMR ensemble
  n.frames <- nrow(pdb.multi$xyz)
  # Select alpha-C index
  ca.ind <- atom.select(pdb.multi, string = "calpha")
  # Pairwise rmsd alpha-C
  dmat <- rmsd(a = pdb.multi, a.ind = ca.ind$xyz, fit = FALSE, ncore = 1)
  # Index of the reference conformer
  ref.frame <- apply(dmat, 1, sum) %>% which.min()
  # Set tmp dir
  tmp.dir <- paste(tempdir(), "/nmr_tmp/", sep = "")
  # Check if the tmp folder exists, if not, create it
  if (!dir.exists(tmp.dir)) {
    dir.create(tmp.dir)
  }
  # Save each conformers in NMR pdb in tmp folder
  for (n in 1:n.frames){
    pdb.fn <- paste(tmp.dir, n, ".pdb", sep = "")
    write.pdb(pdb = pdb, xyz = pdb.multi$xyz[n,], file = pdb.fn)
  }
  # Read the select reference PDB from NMR Ensemble
  ref.fn <- paste(tmp.dir, ref.frame, ".pdb", sep = "")
  ref.pdb <- read.pdb(ref.fn)
  ref <- pdbseq(ref.pdb) %>% unname() %>% paste(collapse = "") %>% AAStringSet()
  # Set reference PDB file path for TM-align
  names(ref) <- ref.fn
  # Read other non-reference NMR conformers
  fa <- rep(ref, n.frames - 1)
  # Set non-reference NMR conformer PDB files path for TM-align
  names(fa) <- paste(tmp.dir, (1:n.frames)[-ref.frame], ".pdb", sep = "")
  # Get residue-wise distance matrix from TM-align
  # Query is all non-reference pdbs in fa
  # Target is the reference pdb in ref
  d.mat <- tmalign(ref = ref, fa = fa,
                   tmalign.d = tmalign.d, tmalign.path = tmalign.path)
  # Merge reference pdb and other conformers in a single MSA with no indel
  fa <- c(ref, fa)
  temp.fa.fn <- paste(tempdir(), "/pca_aln.fa", sep = "")
  writeXStringSet(fa, temp.fa.fn, width = 2048)
  # Unaligned, raw alpha-C coordinates are stored in pdbs$xyz
  pdbs <- read.fasta(temp.fa.fn) %>% read.fasta.pdb()
  # Coordinate superposition with the Kabsch algorithm
  # Superpose all other conformers to the reference pdb
  xyz <- pdbfit(pdbs)
  gaps.pos <- gap.inspect(pdbs$xyz)
  # Input matrix for WPCA 
  xyz <- xyz[,gaps.pos$f.inds]
  # Calculate weight using residue-wise distance matrix from TM-align 
  w <- cal.weight.gamma(d.mat)
  wpca <- Wpca(xyz, wcol = w, corr = T)
  # Clean tmp files
  if (length(list.files(tmp.dir)) != 0){
    file.remove(list.files(tmp.dir, full.names = T))
  }
  return(wpca)
}
###############################################################################
plot.nmr.esm <- function(nmr.wpca = nmr.wpca, # Object return from wpca.nmr()
                         esm.wpca = esm.wpca, # Object return from wpca.esm()
                         nmr.pc = 3, # First n-th PC select from wpca of NMR
                         esm.pc = 6 # First n-th PC select from wpca of ESM3
                         ){
  nmr <- nmr.wpca$rotation[,1:nmr.pc]
  esm <- esm.wpca$rotation[,1:esm.pc]
  
  colnames(nmr) <- paste("NMR_PC", 1:nmr.pc, sep = "")
  colnames(esm) <- paste("esm_PC", 1:esm.pc, sep = "")
  x <- cbind(nmr, esm)
  
  mat <- cor(x)
  mat.long <- melt(mat)
  # Compute absolute value of eigenvector dot product for wpca of NMR vs ESM3
  evdp <- c()
  for (i in 1:nrow(mat.long)){
    evdp[i] <- abs(x[,mat.long[i,1]] %*% x[,mat.long[i,2]])
  }
  mat.long$value <- evdp
  mat.dp <- acast(mat.long, Var1~Var2, value.var = "value")
  mat.dp[1:nmr.pc, (nmr.pc+1):(nmr.pc+esm.pc)] %>%
    corrplot(addCoef.col = "black")
}
