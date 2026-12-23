

### Create cell matrices for landcover inputs to unified STAR ----

library(dplyr)
library(tidyr)
library(stringr)
library(stringi)
library(ggplot2)
library(Matrix)
library(terra)


# Raster templates
r.template = rast("../AOH_ProcessedInputs/raster_templates/STAR_template_50km.tif")

print(res(r.template))
print(ncell(r.template))


##   Unified crosswalk
XWalk <- read.csv("../AOH_ProcessedInputs/crosswalk_unified_long.csv",
                  colClasses = c(code = "character"))
head(XWalk)

## CGLS classes 
CGLS_values <- XWalk %>% filter(Pipeline == "terrestrial") %>% select(GeogCoverName,GeogCoverCode) %>% distinct() %>% 
  filter(GeogCoverCode != "CGLS_X") %>% 
  mutate(GeogCoverCode = str_extract(GeogCoverCode, "[0-9]+"))


## get list of raster files
out.dir = "../RawData/LandCover_Copernicus2019/FractionalCover50km_Mollweide"
f.rast = list.files(out.dir, ".tif$", full.names = T)


## add filepaths to CGLS codes
CGLS_values = data.frame(filepath = list.files(out.dir, ".tif$", full.names = T),
                         nm = gsub(".tif","",list.files(out.dir, ".tif$", full.names = F))) %>% 
  mutate(value = as.numeric(str_extract(nm, "[0-9]+"))) %>% 
  arrange(value)



## Convert raster to column in sparse Matrix
## first row
if(file.exists("../AOH_ProcessedInputs/m.cell_TLC.RData")){
  load("../AOH_ProcessedInputs/m.cell_TLC.RData")
} else {
  i = 1
  print(i)
  r.tmp = rast(CGLS_values$filepath[i])
  m.cell_TLC = Matrix(matrix(values(r.tmp),
                             ncol = 1),
                      sparse = TRUE)
  colnames(m.cell_TLC)[i] = CGLS_values$nm[i]
  save(m.cell_TLC, file = "../AOH_ProcessedInputs/m.cell_TLC.RData")
  gc()
  }

if(ncol(m.cell_TLC) == 1){
  for(i in 2:nrow(CGLS_values)){
    print(i)
    print(CGLS_values$nm[i])
    r.tmp = rast(CGLS_values$filepath[i])
    m.cell_TLC = cbind(m.cell_TLC, 
                       values(r.tmp))
    colnames(m.cell_TLC)[ncol(m.cell_TLC)] = CGLS_values$nm[i]
    save(m.cell_TLC, file = "../AOH_ProcessedInputs/m.cell_TLC.RData")
    print("saved")
    gc()
  }
}



## Add missing terrestrial landcover over islands --
if(!"CGLS_X_MissingTerrestrialLandcover" %in% colnames(m.cell_TLC)){
  load("../AOH_ProcessedInputs/m.cell_TLC.RData")
  r.tmp = rast("../AOH_ProcessedInputs/OpenSeaOverislands_Mollweide50km.tif")
  colnames(m.cell_TLC)
  
  CGLS_values <- XWalk %>% filter(Pipeline == "terrestrial") %>% select(GeogCoverName,GeogCoverCode) %>% distinct() %>% 
    filter(GeogCoverCode == "CGLS_X")
  
  m.cell_TLC = cbind(m.cell_TLC, 
                     values(r.tmp))
  colnames(m.cell_TLC)[ncol(m.cell_TLC)] = paste(CGLS_values$GeogCoverCode, CGLS_values$GeogCoverName, sep = "_")
  save(m.cell_TLC, file = "../AOH_ProcessedInputs/m.cell_TLC.RData")
} else {print("CGLS_X_MissingTerrestrialLandcover -- present")}




### PART 2: Wetland cover matrix ----

## get list of raster files
out.dir = "../RawData/GLWDv2.0/GLWD_v2_0_area_by_class_pct_50kmMoll"
f.rast = list.files(out.dir, ".tif$")

## add Combine filepaths and names for GLWDv2 layers
GLWDv2_values = data.frame(filepath = list.files(out.dir, ".tif$", full.names = T),
                         filename = list.files(out.dir, ".tif$"),
                         nm = gsub(".tif","",f.rast)) %>% 
  mutate(value = as.numeric(str_extract(nm, "[0-9]+")),
         nm = paste0("GLWD_", value)) %>% 
  arrange(value)
  

## Convert raster to column in sparse Matrix
## first row
if(file.exists("../AOH_ProcessedInputs/m_cell_LC_FW2.RData")){
  load("../AOH_ProcessedInputs/m_cell_LC_FW2.RData")
} else {
  i = 1
  print(i)
  r.tmp = rast(GLWDv2_values$filepath[i])
  m_cell_LC_FW2 = Matrix(matrix(values(r.tmp),
                             ncol = 1),
                      sparse = TRUE)
  colnames(m_cell_LC_FW2)[i] = GLWDv2_values$nm[i]
  save(m.cell_TLC, file = "../AOH_ProcessedInputs/m_cell_LC_FW2.RData")
  gc()
}

if(ncol(m_cell_LC_FW2) == 1){
  for(i in 2:nrow(GLWDv2_values)){
    print(i)
    print(GLWDv2_values$nm[i])
    r.tmp = rast(GLWDv2_values$filepath[i])
    m_cell_LC_FW2 = cbind(m_cell_LC_FW2, 
                       values(r.tmp))
    colnames(m_cell_LC_FW2)[ncol(m_cell_LC_FW2)] = GLWDv2_values$nm[i]
    save(m_cell_LC_FW2, file = "../AOH_ProcessedInputs/m_cell_LC_FW2.RData")
    print("saved")
    gc()
  }
}

## Add Karst
if(!"Karst" %in% colnames(m_cell_LC_FW2)){
  load("../AOH_ProcessedInputs/m_cell_LC_FW2.RData")

  poly.karst = st_read("../RawData/Karst/WHYMAP_WOKAM/shp/whymap_karst_v1_poly.gpkg")
  r.tmp = terra::rasterize(poly.karst,
                           r.template,
                           background = 0,
                           touches = T)

  m.cell_TLC = cbind(m_cell_LC_FW2, 
                     values(r.tmp))
  colnames(m_cell_LC_FW2)[ncol(m_cell_LC_FW2)] = "Karst"
  save(m_cell_LC_FW2, file = "../AOH_ProcessedInputs/m_cell_LC_FW2.RData")
} else {print("Karst -- Complete")}



## PART 3 - GET ####
out.dir = "../RawData/IUCNEcosystemsv2.1.3/Mollweide_binary50km_max"
## list ecosystem typology layers
f = list.files(out.dir, ".tif$")
f[1:10]
f_codes = str_extract(f, "^[SFMT]+[0-9.]+(?=\\.)")
f[which(is.na(f_codes))] # none - good
f = list.files(out.dir, ".tif$", full.names = T)

## Get relevant classes from crosswalk
Xwalk <- read.csv("../AOH_ProcessedInputs/crosswalk_unified_long.csv", colClasses = "character") %>% 
  filter(Pipeline == "marine")
l.MLC <- f[which(f_codes %in% Xwalk$GeogCoverCode)]
f_codes <- f_codes[which(f_codes %in% Xwalk$GeogCoverCode)]



## make each raster a column in sparse matrix
## 1. Read in all rasters
r.MC <- rast(lapply(f,terra::rast))

## Reclassify all, NA -> 0
r.MC <- terra::classify(r.MC, 
                       matrix(c(NA,0),ncol=2, byrow = T),
                       include.lowest = T, right = NA)
## 2. Initiate sparse matrix
m.cell_MC = Matrix(matrix(values(r.MC[[1]]),
                          ncol = 1),
                   sparse = TRUE)
colnames(m.cell_MC)[1] = f_codes[1]
gc()

## 3. Iterate through remaining
for(i in 2:nlyr(r.MC)){
  m.cell_MC = m.cell_MC %>% 
    cbind(values(r.MC[[i]]))
  colnames(m.cell_MC)[ncol(m.cell_MC)] = f_codes[i]
  gc()
}
save(m.cell_MC, file = "../AOH_ProcessedInputs/m.cell_MC.RData")
