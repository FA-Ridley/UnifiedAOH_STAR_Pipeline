

## Sum all included 'inland' landcover classes 

library(tidyverse)
library(terra)
library(Matrix)

## load LC matrices 

## GLWDv2
load("../AOH_processedInputs/m_cell_LC_FW2.RData")

# ## Terrestrial
load(file = "../AOH_ProcessedInputs/m.cell_TLC.RData")


## unified crosswalk
XWalk <- read.csv("../AOH_ProcessedInputs/crosswalk_unified_long.csv", colClasses = "character") %>% 
  filter(Pipeline %in% c("freshwater", "terrestrial"),
         !GeogCoverCode == "Karst") ## don't want subterranean aquifers to contribute to mask

## consolidate naming of codes in crosswalk to match naming of columns in matrix
## GLWDv2
summary(as.factor(XWalk$GeogCoverCode))
l.names_FW = colnames(m_cell_LC_FW2)
col.include.FW = which(l.names_FW %in% XWalk$GeogCoverCode) ## correct

## Terrestrial
summary(as.factor(XWalk$GeogCoverCode))
l.names_TLC <- str_extract(colnames(m.cell_TLC), "CGLS_[0-9X]+")
l.names_TLC
col.include.T = which(l.names_TLC %in% XWalk$GeogCoverCode) ## correct



## Generate summed fractional landcover
r.template = rast("../AOH_ProcessedInputs/raster_templates/STAR_template_50km.tif")

## FRESHWATER
m.AOH.FW <- Matrix(matrix(rowSums(m_cell_LC_FW2[,c(col.include.FW), drop = FALSE], na.rm = T),
                                      ncol = 1),
                               sparse = TRUE)
colnames(m.AOH.FW) <- "TotalFWAOH_FractionalCover"
r.TotalFractionalCover_FW <- r.template
values(r.TotalFractionalCover_FW) <- m.AOH.FW[,"TotalFWAOH_FractionalCover"]
names(r.TotalFractionalCover_FW) <- "TotalFractionalCover_InlandAquatic"
#plot(r.TotalFractionalCover_FW)
rm(m.AOH.FW)
writeRaster(r.TotalFractionalCover_FW, "../AOH_ProcessedInputs/TotalFractionalCover_GLWDv2.tif",
            overwrite= T)

rm(m_cell_LC_FW2, r.TotalFractionalCover_FW)

## TERRESTRIAL
### All CGLS classes - to make mask
gc()
m.AOH.T <- Matrix(matrix(rowSums(m.cell_TLC, na.rm = T),
                         ncol = 1),
                  sparse = TRUE) ## option change 

colnames(m.AOH.T) <- "TotalTerrAOH_FractionalCover"
r.TotalFractionalCover_T <- r.template
values(r.TotalFractionalCover_T) <- m.AOH.T[,"TotalTerrAOH_FractionalCover"]
names(r.TotalFractionalCover_T) <- "TotalFractionalCover_InlandDry"
#plot(r.TotalFractionalCover_T)
rm(m.AOH.T)
writeRaster(r.TotalFractionalCover_T, "../AOH_ProcessedInputs/TotalFractionalCover_CGLS100.tif", overwrite = T)



## Included classes only - create theoretical max terrestrial AOH
XWalk <- XWalk %>% filter(name != "MaskOnly")
col.include.T = which(l.names_TLC %in% XWalk$GeogCoverCode) ##
m.AOH.T <- Matrix(matrix(rowSums(m.cell_TLC[,c(col.include.T), drop = FALSE], na.rm = T),
                          ncol = 1),
                   sparse = TRUE)
colnames(m.AOH.T) <- "TotalTerrAOH_FractionalCover"
r.TotalFractionalCover_T <- r.template
values(r.TotalFractionalCover_T) <- m.AOH.T[,"TotalTerrAOH_FractionalCover"]
names(r.TotalFractionalCover_T) <- "TheoreticalMax_TerrAOH"
#plot(r.TotalFractionalCover_T)
rm(m.AOH.T)
writeRaster(r.TotalFractionalCover_T, "../AOH_ProcessedInputs/TheoreticalMax_TerrestrialAOH_FractionCellCover.tif", overwrite = T)

r.ext = rast("../AOH_ProcessedInputs/UnifiedGeographicExtent_binary_CGLS1km_mollweide.tif") ## to refine to total global extent in mollweide
r.FW <- rast("../AOH_ProcessedInputs/TotalFractionalCover_GLWDv2.tif")
r.maxAOH <- r.FW + r.TotalFractionalCover_T
r.maxAOH <- r.maxAOH * r.ext
writeRaster(r.maxAOH, "../AOH_ProcessedInputs/TheoreticalMax_InlandAOH_FractionCellCover.tif", overwrite = T)



## Part 2 - Create Inland/Marine masks ----
## Load both back in sums of all inland LC classes and sum
rm(list=ls())
gc()

r.ext = rast("../AOH_ProcessedInputs/UnifiedGeographicExtent_binary_CGLS1km_mollweide.tif") ## to refine to total global extent in mollweide
r.FW <- rast("../AOH_ProcessedInputs/TotalFractionalCover_GLWDv2.tif")
r.T <- rast("../AOH_ProcessedInputs/TotalFractionalCover_CGLS100.tif")

r.TotalInland <- r.FW + r.T
r.TotalInland <-  r.TotalInland * r.ext
writeRaster(r.TotalInland,
            "../AOH_ProcessedInputs/TotalFractionalCover_InlandLandcover.tif",
            overwrite = T)

r.Inland_mask <- terra::classify(
  r.TotalInland,
  rcl = matrix(
    c(1,Inf,1),
    ncol=3, byrow = T), 
  include.lowest = T, right = NA
)
writeRaster(r.Inland_mask,
            "../AOH_ProcessedInputs/Mask_FractionInland_CGLS100GLWDv2.tif",
            overwrite = T)




