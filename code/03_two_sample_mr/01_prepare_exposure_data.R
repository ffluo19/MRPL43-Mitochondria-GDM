#install.packages("devtools")  # If "devtools" is not installed, this line can install it.
#devtools::install_github("MRCIEU/TwoSampleMR")  # This line uses devtools to install the 'TwoSampleMR' package from GitHub.

# Load required packages
library(TwoSampleMR)
inputFile = "exposureID.txt"

rt = read.table(inputFile, header = TRUE, sep = "\t", check.names = FALSE)
outTab = data.frame()

for (id in rt$ID) {
  cat("Extracting: ", id, "\n")
  expoData = extract_instruments(
    outcomes = id,
    p1 = 5e-08,
    clump = TRUE,
    kb = 10000,
    r2 = 0.001
  )
  outTab = rbind(outTab, expoData)
}

write.csv(outTab, file = "exposure_data.csv", row.names = FALSE)  
# Write 'outTab' to the CSV file "exposure_data.csv" without row names.

exposure_dat=outTab

exposure_dat$F_stat <- (exposure_dat$beta.exposure / exposure_dat$se.exposure)^2
# Remove weak instruments with F < 10
exposure_dat <- exposure_dat[exposure_dat$F_stat > 10, ]

write.csv(exposure_dat, file = "exposure.F10.csv", row.names = FALSE)
