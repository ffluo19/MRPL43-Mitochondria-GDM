#################### Virtual Overexpression Analysis Function ####################
# Parameter Description:
# countMatrix : Gene expression matrix (rows = genes, columns = cells)
# gOE         : Target overexpression gene name
# oe_factor   : Overexpression fold change (default 10)
# ...         : Other parameters
# Return: A list containing $tensorNetworks, $manifoldAlignment, $diffRegulation

.qcCountMatrix <- function(countMatrix,
maxMTratio = 0.1,
minLibSize = 500,
minPCT = 0,
removeOutlierCells = TRUE) {
if (is.data.frame(countMatrix)) {
warning(
"countMatrix is a data.frame; pass the sparse matrix directly to avoid a large dense allocation",
call. = FALSE
)
countMatrix <- as.matrix(countMatrix)
}
if (length(dim(countMatrix)) != 2L) {
stop("countMatrix must be a two-dimensional genes x cells matrix")
}
if (is.null(rownames(countMatrix)) || is.null(colnames(countMatrix))) {
stop("countMatrix must have both gene and cell names")
}
if (anyDuplicated(rownames(countMatrix))) {
stop("countMatrix contains duplicated gene names")
}

nCellsInit <- ncol(countMatrix)
nGenesInit <- nrow(countMatrix)

countMatrix[countMatrix < 0] <- 0
lSize <- Matrix::colSums(countMatrix)
countMatrix <- countMatrix[, lSize > minLibSize, drop = FALSE]
if (ncol(countMatrix) == 0L) {
stop("No cells remain after the library-size filter")
}

if (isTRUE(removeOutlierCells)) {
lSize <- Matrix::colSums(countMatrix)
outliers <- boxplot.stats(lSize)$out
countMatrix <- countMatrix[, !lSize %in% outliers, drop = FALSE]
}

mtGenes <- grepl("^MT-", toupper(rownames(countMatrix)))
if (any(mtGenes)) {
# drop = FALSE is essential when only one mitochondrial gene is present.
mtRate <- Matrix::colSums(countMatrix[mtGenes, , drop = FALSE]) /
Matrix::colSums(countMatrix)
countMatrix <- countMatrix[, mtRate < maxMTratio, drop = FALSE]
}
if (ncol(countMatrix) == 0L) {
stop("No cells remain after mitochondrial-ratio filtering")
}

expressed <- Matrix::rowMeans(countMatrix != 0) > minPCT
countMatrix <- countMatrix[expressed, , drop = FALSE]
if (nrow(countMatrix) == 0L) {
stop("No genes remain after expression filtering")
}

message(
sprintf(
"QC complete: %d/%d genes and %d/%d cells retained",
nrow(countMatrix), nGenesInit, ncol(countMatrix), nCellsInit
)
)
countMatrix
}

scTenifoldOE <- function(countMatrix,
gOE,
oe_factor = 10,
qc = TRUE,
qc_mtThreshold = 0.1,
qc_minLSize = 500,
qc_minCells = 25,
nc_lambda = 0,
nc_nNet = 10,
nc_nCells = 500,
nc_nComp = 3,
nc_scaleScores = TRUE,
nc_symmetric = FALSE,
nc_q = 0.9,
td_K = 3,
td_maxIter = 1000,
td_maxError = 1e-5,
td_nDecimal = 3,
ma_nDim = 2,
nCores = parallel::detectCores()) {

cli::cli_h1("scTenifoldOE")
cli::cli_alert_info("Simulating {gOE} gene overexpression (factor = {oe_factor})")

# Check whether target gene exists
if (!gOE %in% rownames(countMatrix)) {
cli::cli_alert_danger("{gOE} is not present in the count matrix")
cli::cli_abort("{gOE} not found")
}

# Optional quality control
if (isTRUE(qc)) {
countMatrix <- .qcCountMatrix(
countMatrix,
maxMTratio = qc_mtThreshold,
minPCT = 0,
minLibSize = qc_minLSize
)
if (!gOE %in% rownames(countMatrix)) {
cli::cli_abort("{gOE} lost after QC")
}
}

# Step 1: Construct multiple subnetworks
cli::cli_alert_info("Building {nc_nNet} networks with {nc_nCells} cells each...")
WT_networks <- scTenifoldNet::makeNetworks(
X = countMatrix,
q = nc_q,
nNet = nc_nNet,
nCells = nc_nCells,
scaleScores = nc_scaleScores,
symmetric = nc_symmetric,
nComp = nc_nComp,
nCores = nCores
)

# Step 2: Tensor decomposition to obtain consensus network
cli::cli_alert_info("Tensor decomposition (K = {td_K})...")
WT_tensor <- scTenifoldNet::tensorDecomposition(
xList = WT_networks,
K = td_K,
maxError = td_maxError,
maxIter = td_maxIter,
nDecimal = td_nDecimal
)
WT <- WT_tensor$X

# Step 3: Post-processing following official workflow (strictDirection, diag, transpose)
WT <- scTenifoldKnk:::strictDirection(WT, lambda = nc_lambda)
WT <- as.matrix(WT)
diag(WT) <- 0
WT <- t(WT)
cli::cli_alert_success("Prepared WT adjacency matrix")

# Step 4: Simulate overexpression
cli::cli_alert_info("Simulating overexpression of {gOE}")
OE <- WT
OE[gOE, ] <- OE[gOE, ] * oe_factor

# Step 5: Manifold alignment
cli::cli_alert_info("Manifold alignment (d = {ma_nDim})...")
MA <- scTenifoldNet::manifoldAlignment(WT, OE, d = ma_nDim, nCores = nCores)

# Step 6: Identify differentially regulated genes (using official function)
DR <- scTenifoldKnk:::dRegulation(MA, gKO = gOE)

# Assemble output
outputList <- list()
outputList$tensorNetworks$WT <- Matrix::Matrix(WT)
outputList$tensorNetworks$OE <- Matrix::Matrix(OE)
outputList$manifoldAlignment <- MA
outputList$diffRegulation <- DR

cli::cli_alert_success("Finished scTenifoldOE for {gOE}")
return(outputList)
}



#################### Method 2: Starting from expression matrix ####################
scTenifoldOE2 <- function(countMatrix, gOE, nCores = 5) {

# 1. Filter: retain genes expressed in ≥5% of cells
min.cells <- ncol(countMatrix) * 0.05
countMatrix <- countMatrix[rowSums(countMatrix > 0) >= min.cells, ]

# 2. Random downsampling: maximum 10,000 cells
if(ncol(countMatrix) > 10000){
set.seed(123)
countMatrix <- countMatrix[, sample(ncol(countMatrix), 10000)]
}

# 3. Check whether target gene exists
if(!gOE %in% rownames(countMatrix)){
stop(paste(gOE, "not found or filtered out (expressed in <5% of cells)"))
}

# 4. Simulate overexpression: additive scheme → +1 across all cells (strict implementation from manuscript)
oeMatrix <- countMatrix
oeMatrix[gOE, ] <- oeMatrix[gOE, ] + 1

# 5. Construct wild-type and overexpression networks (parameters matched to manuscript)
res <- scTenifoldNet::scTenifoldNet(
X = countMatrix,        # WT
Y = oeMatrix,           # OE
qc = FALSE,             # Pre-filtered manually
nc_nNet = 10,           # Manuscript: nNet = 10
nc_nCells = 200,        # Manuscript: nCells = 200
nc_nComp = 3,           # Manuscript: nComp = 3
td_K = 3,               # Manuscript: K = 3
nCores = nCores
)

message(paste0("Virtual overexpression completed for: ", gOE))
return(res)
}
