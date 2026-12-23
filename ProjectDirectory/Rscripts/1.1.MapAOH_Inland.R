

## 1.0 Generate Unified AOH - Inland track 
## Info unified AOH = inland AOH + marine AOH

## author: Chess Ridley 
## status: complete
## last updated: 15.06.2026

## 0.1 Setup environment ----
library(tidyverse)
library(Matrix)
library(data.table)

library(sf)
library(terra)

## Specify batch ----
## the batches that have been configured
batches = c("amph1", "amph2", "amph3", "amph4", "amph5", "amph6",
            "bird1", "bird2", "bird3", "bird4", "bird5",
            "mam1", "mam2", "mam3", "mam4", 
            "rept1", "rept2", "rept3", "rept4", "rept5",
            "FWFish1", "FWFish2", "FWFish3", "FWFish4", "FWFish5", "FWFish6",
            "DWDec1", "FWOdo1",
            "MFish1", "MFish2", "MFish3", "MFish4",
            "ShRaChi1", "ShRaChi2", "ShRaChi3", "ShRaChi4",
            "corals", "MOther", "MFFish",
            "test") ## test = random sample of birds that occur in marine and either FW or T systems

for(batch.name in batches[7:11]) {
  print(batch.name)

## code is designed to work within an R project where working directory is set automatically
## Working directory should be the project directory with 'RawData' & 'AOH_ProcessedInputs' in the immediate parent directory
## The project directory should already contain the directories 'output_STAR' & 'WorkingData' containing pre-processed species data

## 0.2 Load global inputs ----
## 0.2.1 Landcover matrices ----
## unzip if not already
if(!file.exists("../AOH_ProcessedInputs/m_cell_LC_FW2.RData") & file.exists("../AOH_ProcessedInputs/m_cell_LC_FW2.zip")){
  utils::unzip("../AOH_ProcessedInputs/m_cell_LC_FW2.zip", exdir = "../AOH_ProcessedInputs")
}


# # Freshwater --
load("../AOH_ProcessedInputs/m_cell_LC_FW2.RData")
# Terrestrial --
load("../AOH_ProcessedInputs/m.cell_TLC.RData")
## combine into one matrix
m.cell_LC <- cbind(m.cell_TLC, m_cell_LC_FW2)
l.names_LC <- c(colnames(m.cell_TLC), colnames(m_cell_LC_FW2)) 
rm(m_cell_LC_FW2, m.cell_TLC)

# Marine
# load("../AOH_ProcessedInputs/m.cell_MC.RData")
# m.cell_LC <- m.cell_MC
# rm(m.cell_MC)

## 0.2.2 Crosswalk table ----
Xwalk <- read.csv("../AOH_ProcessedInputs/crosswalk_unified_long.csv", colClasses = "character") %>% 
  filter(name != "MaskOnly")
## Inland track
Xwalk <- Xwalk %>% filter(Pipeline %in% c("freshwater", "terrestrial"))
## Marine track
#Xwalk <- Xwalk %>% filter(Pipeline %in% c("marine"))

## make sure codes match
length(which(unique(Xwalk$GeogCoverCode) %in% l.names_LC))
length(unique(Xwalk$GeogCoverCode))

## Inland
l.names_LC[str_detect(l.names_LC, "^CGLS_")] <- str_extract(l.names_LC[str_detect(l.names_LC, "^CGLS_")],
                                                            "CGLS_[X0-9]+")
Xwalk$GeogCoverCode <- gsub("GLWD_", "GLWDv2_", Xwalk$GeogCoverCode) ## match naming of columns in matrix

## Marine
## No adjustments necessary

## 0.2.3 Species' habitat data ----
species_meta <- read.csv("WorkingData/2025-2_Unified_habitatData.csv",
                         as.is = T,
                         colClasses = c("Habitat_present"="character",
                                        "RLcode" = "factor",
                                        "RLStatus" = "factor",
                                        "group" = "factor"))[,-1]

##  0.2.4 Raster template ----
r.template = rast("../AOH_ProcessedInputs/raster_templates/STAR_template_1000m.tif")

##  0.2.5 inland elevation ----
DEM_min <- rast("../RawData/FABDEM/FABDEM_50km_min_patched.tif")
DEM_max <- rast("../RawData/FABDEM/FABDEM_50km_max_patched.tif")

##  0.2.6 Marine Bathymetry ----
# DEP_min <- rast("../RawData/GEBCO/GEBCO2025_SubIce_GlobalMollweide1km_min.tif")
# DEP_max <- rast("../RawData/GEBCO/GEBCO2025_SubIce_GlobalMollweide1km_max.tif")

##  0.2.7: Inland/marine mask ----
r.inland <- rast("../AOH_ProcessedInputs/Mask_FractionInland_CGLS100GLWDv2.tif")
#marine
#r.inland <- 1 - rast("../AOH_ProcessedInputs/Mask_FractionInland_CGLS100GLWDv2.tif") # 100% inland = 0


print(ls())



## 0.3 Batch-specific inputs and data pre-processing ----
print("Setting up batches and loading polygons")

f_shp <- list.files("../RawData/IUCNRedList_2025-2/polygons", ".shp$|.gpkg$", full.names = T, recursive = T)

## 0.3.2 - FUNCTIONS to pre-process shapefiles ----
## function to read in shapefiles
my_st_read <- function(file = f_shp[5]){
  poly.tmp <- st_read(file)
  if(str_detect(file, "CEPHALOPOD")){
    poly.tmp <- poly.tmp %>% mutate(generalisd = NA)
    colnames(poly.tmp) <- tolower(colnames(poly.tmp))
  } else{
    if(names(as.data.frame(poly.tmp))[25] == "terrestria"){
      poly.tmp = poly.tmp %>% rename(terrestrial = terrestria)
    } else if(names(as.data.frame(poly.tmp))[25] == "terrestial"){
      poly.tmp = poly.tmp %>% rename(terrestrial = terrestial)
    }}
  if(str_detect(file, "CEPHALOPOD")){
    poly.tmp <- poly.tmp %>% dplyr::select(id_no, sci_name, presence,origin, seasonal, generalisd) %>% 
      rename(scientificname = sci_name)
  } else{
    poly.tmp <- poly.tmp %>%
      rename(scientificName = sci_name) %>%
      dplyr::select(id_no, scientificName, presence,origin, seasonal, generalisd)
    names(poly.tmp) <- tolower(names(poly.tmp))
  }
  return(poly.tmp)
}

## function to combine list of polygons --
rbindpoly <- function(l.poly = l.poly){
  if(length(l.poly)>1){
    ## combine shapefiles
    poly.range <- l.poly[[1]]
    for(i in 2:length(l.poly)){
      poly.range = rbind(poly.range, l.poly[[i]])
    }
  } else if(length(l.poly) == 1){
    poly.range <- l.poly[[1]]
  }
  return(poly.range)
}

## 0.3.3 Setup batches ----

if(str_detect(batch.name, "amph")){
  ## get polygons
  f_tmp = f_shp[str_detect(f_shp, "AMPHIBIAN")]
  l.poly <- lapply(f_tmp, my_st_read)
  poly.range <- rbindpoly(l.poly)
  rm(l.poly)
  ## species list 
  species = unique(species_meta[species_meta$group == "Amphibian","scientificName"])
  ## Get number in the batch name
  n = str_extract(batch.name, "[0-9]+")
  if(n == 1){
    species = species[str_detect(species, "^[A-Ba-b]")]
  } else if(n == 2){
    species = species[str_detect(species, "^[C-Fc-f]")]
  } else if(n == 3){
    species = species[str_detect(species, "^[G-Lg-l]")]
  } else if(n == 4){
    species = species[str_detect(species, "^[M-Om-o]")]
  } else if(n == 5){
    species = species[str_detect(species, "^[Pp]")]
  } else if(n == 6){
    species = species[str_detect(species, "^[Q-Zq-z]")]
  }
} else if(str_detect(batch.name, "bird")){
  ## get polygons
  f = list.files("../RawData/IUCNRedList_2025-2/polygons", ".gpkg$", full.names = T, recursive = T)
  poly.tmp <- sf::st_read(f)
  poly.range <- poly.tmp %>%
    select(sisid, sci_name, presence, origin, seasonal, generalisd) %>%
    rename(id_no = sisid,
           scientificname = sci_name,
           geometry = geom)
  ## get species list
  species = unique(species_meta[species_meta$group == "Bird","scientificName"])
  ## Get number in the batch name
  n = str_extract(batch.name, "[0-9]+")
  if(n == 1){
    species = species[str_detect(species, "^[ABDabd]")]
  } else if(n == 2){
    species = species[str_detect(species, "^[CEFHcefh]")]
  } else if(n == 3){
    species = species[str_detect(species, "^[GI-Ogi-o]")]
  } else if(n == 4){
    species = species[str_detect(species, "^[P-Rp-r]")]
  } else if(n == 5){
    species = species[str_detect(species, "^[S-Zs-z]")]
  }
  
} else if(str_detect(batch.name, "rept")){
  ## get polygons
  f_tmp = f_shp[str_detect(f_shp, "REPTILES")]
  l.poly <- lapply(f_tmp, my_st_read)
  poly.range <- rbindpoly(l.poly)
  rm(l.poly)
  ## get species list
  species = unique(species_meta[species_meta$group == "Reptile","scientificName"])
  ## Get number in the batch name
  n = str_extract(batch.name, "[0-9]+")
  if(n == 1){
    species = species[str_detect(species, "^[A-Ba-b]")]
  } else if(n == 2){
    species = species[str_detect(species, "^[C-Dc-d]")]
  } else if(n == 3){
    species = species[str_detect(species, "^[E-Le-l]")]
  } else if(n == 4){
    species = species[str_detect(species, "^[M-Qm-q]")]
  } else if(n == 5){
    species = species[str_detect(species, "^[R-Zr-z]")]
  } 
} else if(str_detect(batch.name, "mam")){
  ## get polygons
  f_tmp = f_shp[str_detect(f_shp, "MAMMALS")]
  l.poly <- lapply(f_tmp, my_st_read)
  poly.range <- rbindpoly(l.poly)
  rm(l.poly)
  ## get species list
  species = unique(species_meta[species_meta$group == "Mammal","scientificName"])
  ## Get number in the batch name
  n = str_extract(batch.name, "[0-9]+")
  if(n == 1){
    species = species[str_detect(species, "^[A-Ca-c]")]
  } else if(n == 2){
    species = species[str_detect(species, "^[D-Md-m]")]
  } else if(n == 3){
    species = species[str_detect(species, "^[N-Qn-q]")]
  } else if(n == 4){
    species = species[str_detect(species, "^[R-Zr-z]")]
  } 
} else if(str_detect(batch.name, "FWFish")){
  ## get polygons
  f_tmp = f_shp[str_detect(f_shp, "FW_FISH")]
  l.poly <- lapply(f_tmp, my_st_read)
  poly.range <- rbindpoly(l.poly)
  rm(l.poly)
  ## species list 
  species = unique(species_meta[species_meta$group == "Freshwater fish","scientificName"])
  ## Get number in the batch name
  n = str_extract(batch.name, "[0-9]+")
  if(n == 1){
    species = species[str_detect(species, "^[ABDabd]")]
  } else if(n == 2){
    species = species[str_detect(species, "^[CEFcef]")]
  } else if(n == 3){
    species = species[str_detect(species, "^[G-Kg-k]")]
  } else if(n == 4){
    species = species[str_detect(species, "^[L-Ol-o]")]
  } else if(n == 5){
    species = species[str_detect(species, "^[P-Rp-r]")]
  } else if(n == 6){
    species = species[str_detect(species, "^[S-Zs-z]")]
  } 
} else if(str_detect(batch.name, "FWDec1")){
  ## get polygons
  f_tmp = f_shp[str_detect(f_shp, "FW_CRAYFISH|FW_CRABS|FW_SHRIMP")]
  l.poly <- lapply(f_tmp, my_st_read)
  poly.range <- rbindpoly(l.poly)
  rm(l.poly)
  ## species list 
  species = unique(species_meta[species_meta$group == "Freshwater crabs, crayfish and shrimp","scientificName"])
} else if(str_detect(batch.name, "FWOdo1")){
  ## get polygons
  f_tmp = f_shp[str_detect(f_shp, "FW_ODONAT")]
  l.poly <- lapply(f_tmp, my_st_read)
  poly.range <- rbindpoly(l.poly)
  rm(l.poly)
  ## species list 
  species = unique(species_meta[species_meta$group == "Odonate","scientificName"])
} else if(str_detect(batch.name, "test")){
  ## get polygons
  f = list.files("../RawData/IUCNRedList_2025-2/polygons", ".gpkg$", full.names = T, recursive = T)
  print(f)
  poly.tmp <- sf::st_read(f)
  print(head(poly.tmp))
  poly.range <- poly.tmp %>%
    select(sisid, sci_name, presence, origin, seasonal, generalisd) %>%
    rename(id_no = sisid,
           scientificname = sci_name,
           geometry = geom)
  ## get species list
  if(!file.exists("SpeciesList_test.csv")){
    d.tmp <- species_meta %>% 
      filter(scientificName %in% poly.range$scientificname) %>%
      mutate(n.systems = biome_terrestrial + biome_freshwater + biome_marine) %>% 
      filter(group == "Bird",
             biome_marine == "TRUE",
             n.systems > 1) %>% 
      group_by(RLStatus, biome_terrestrial) %>% slice_sample(n = 10)
    write.csv(d.tmp, "SpeciesList_test.csv", row.names = F)
  } else {
    d.tmp <- read.csv("SpeciesList_test.csv")
  }
  species = unique(species_meta[species_meta$assessmentId %in% d.tmp$assessmentId,"scientificName"])
} else if(str_detect(batch.name, "MOther")){
  ## get polygons
  f_tmp = f_shp[str_detect(f_shp, "LOBSTERS|CEPHALOPODS|MANGROVES|SEAGRASSES")]
  l.poly <- lapply(f_tmp, my_st_read)
  poly.range <- rbindpoly(l.poly)
  rm(l.poly)
  ## species list 
  species = unique(as.data.frame(species_meta %>% 
                                   filter(group %in% c("Mangroves and seagrasses", "Lobster", "Cephalopod")))$scientificName)
} else if(str_detect(batch.name, "corals")){
  ## get polygons
  f_tmp = f_shp[str_detect(f_shp, "CORALS")]
  l.poly <- lapply(f_tmp, my_st_read)
  poly.range <- rbindpoly(l.poly)
  rm(l.poly)
  ## species list 
  species = unique(species_meta[species_meta$group == "Reef-forming corals","scientificName"])
} else if(str_detect(batch.name, "ShRaChi")){
  ## get polygons
  f_tmp = f_shp[str_detect(f_shp, "FISH")]
  l.poly <- lapply(f_tmp, my_st_read)
  poly.range <- rbindpoly(l.poly)
  rm(l.poly)
  ## species list 
  species = unique(species_meta[species_meta$group == "Sharks, Rays & Chimaeras","scientificName"])
  ## Get number in the batch name
  n = str_extract(batch.name, "[0-9]+")
  if(n == 1){
    species = species[str_detect(species, "^[A-Da-d]")]
  } else if(n == 2){
    species = species[str_detect(species, "^[E-Me-m]")]
  } else if(n == 3){
    species = species[str_detect(species, "^[N-Rn-r]")]
  } else if(n == 4){
    species = species[str_detect(species, "^[S-Zs-z]")]
  } 
} else if(str_detect(batch.name, "MFish")){
  ## get polygons
  f_tmp = f_shp[str_detect(f_shp, "MARINEFISH")]
  l.poly <- lapply(f_tmp, my_st_read)
  poly.range <- rbindpoly(l.poly)
  rm(l.poly)
  ## species list 
  species = unique(species_meta[species_meta$group == "Marine fish","scientificName"])
  ## Get number in the batch name
  n = str_extract(batch.name, "[0-9]+")
  if(n == 1){
    species = species[str_detect(species, "^[A-Ba-b]")]
  } else if(n == 2){
    species = species[str_detect(species, "^[C-Fc-f]")]
  } else if(n == 3){
    species = species[str_detect(species, "^[G-Ng-n]")]
  } else if(n == 4){
    species = species[str_detect(species, "^[O-Zo-z]")]
  } 
} else if(str_detect(batch.name, "MFFish")){
  ## get polygons
  f_tmp = f_shp[str_detect(f_shp, "MARINEFISH|FW_FISH")]
  l.poly <- lapply(f_tmp, my_st_read)
  poly.range <- rbindpoly(l.poly)
  rm(l.poly)
  ## species list 
  species = unique(species_meta[species_meta$group == "Marine-Freshwater fish","scientificName"])
  
} else {print("Batch not configured")}


## 0.3.4 Filter range polygons ----
## restrict poly.range to species in meta data
poly.range <- poly.range %>% 
  filter(scientificname %in% species)
colnames(poly.range)[2] <- "scientificName"
print(length(unique(poly.range$scientificName)))

# filter for relevant ranges
## get info on p_e & p_EW
species_pEX <- unique(c(species_meta[species_meta$p_e == "true", c("scientificName")],
                        species_meta[species_meta$p_eW == "true", c("scientificName")]))

### Include possibly extinct parts of the range for species that are possibly extinct
if(length(species_pEX) > 0){
  poly.rangepEX <- poly.range[poly.range$scientificName %in% species_pEX,] %>%
    filter(presence == 1 | presence == 2 | presence == 4) %>%
    filter(origin == 1 | origin == 2 | origin == 6)
}
### Only extant and probably extant parts of the range for all other species 
poly.range <- poly.range[!poly.range$scientificName %in% species_pEX,] %>%
  filter(presence == 1 | presence == 2) %>%
  filter(origin == 1 | origin == 2 | origin == 6)

if(sum(str_detect(ls(), "poly.rangepEX"))>0){
  poly.range = rbind(poly.range, poly.rangepEX)
  rm(poly.rangepEX)
}
rm(species_pEX)


# Remove generalised range maps
print(summary(as.factor(poly.range$generalisd)))
poly.range$generalisd[is.na(poly.range$generalisd)] <- 0 ## assume if missing, range is not generalised
poly.range <- poly.range %>% filter(generalisd == 0)

# transform to mollweide projection
poly.range <- st_transform(poly.range, crs(r.template))

## final list of species to apply AOH mapping to
length(unique(species_meta$scientificName)[unique(species_meta$scientificName) %in% unique(poly.range$scientificName)])
species = species[species %in% unique(poly.range$scientificName)]

print(species[1:10])
print(length(species))


## 1.1 AOH FUNCTIONS ----
print("Creating functions ...")


##        2.1.7: Key functions ----
calculate.AOH <- function(sp.name = species[397], 
                          species_meta){
  s = Sys.time()
  n = c()
  print(sp.name)
  
  ## Get species' habitats ----
  sp.meta = species_meta[species_meta$scientificName == sp.name,]
  Habitats = unique(Xwalk[Xwalk$code %in% sp.meta$Habitat_present, "code"])
  print(Habitats)
  
  ## Check if species is one of the key FW groups and has any un-mapped inland wetlands
  if(sum(sp.meta$Habitat_present %in% c("5.8", "5.9", "5.17"))>0 & 
     unique(sp.meta$group) %in% c("Odonate",
                                  "Freshwater fish",
                                  "Marine-Freshwater fish",
                                  "Freshwater crabs, crayfish and shrimp")){
    FWUnmappedAdjustment = TRUE
  } else {FWUnmappedAdjustment = FALSE}
  
  ## Get species' range polygons
  poly_all <- poly.range %>%
    filter(scientificName == sp.name)
  
  ## Get suitable landcover
  GeogCoverCodes = Xwalk[Xwalk$code %in% sp.meta$Habitat_present, "GeogCoverCode"]
  print(paste0("codes in crosswalk: ", paste0(GeogCoverCodes, collapse = ", ")))
  
  if(length(Habitats)>0 & FWUnmappedAdjustment == FALSE){
    ## Identify landcover classes to include
    col.include = which(l.names_LC %in% GeogCoverCodes)
    print(paste0("colnames in LC matrix: ", paste0(l.names_LC[col.include], collapse = ", ")))
    
    ## Sum relevant landcover classes
    if(length(col.include) > 0){  ## sum if LC in both
      m.LC.habitat <- Matrix(matrix(rowSums(m.cell_LC[,c(col.include), drop = F], na.rm = T),
                                    ncol = 1),
                             sparse = TRUE)
      
    } else if(length(col.include) == 0){ ## if no relevant landcover classes - make empty matrix
      m.LC.habitat <- Matrix(matrix(rep(0, length.out = ncell(r.template)),
                                    ncol = 1),
                             sparse = TRUE)
    }
    
    colnames(m.LC.habitat) <- "TotalLandcover_FractionalCover"
    #    gc()
    m.LC.habitat[m.LC.habitat > 1] <- 1 ## set maximum fractional cover per cell to 1 (100%)
    
  } else { #i.e if either no mapped habitats or at least one unmapped FW for a FW group
    ## Add additional flag to notes if no relevant habitats for the species -- easier checking why species inland range == 0
    if(FWUnmappedAdjustment == TRUE){
      n = c(n, "FW group with unmapped FW habitat") ## this to be applied regardless of presence of other habitats
    }
    if(length(Habitats) == 0) {
      n = c(n, "No Inland Habitats")
    }
  }
  
  ## Step 2: Refine by range ----
  #    gc()
  if(nrow(poly_all) >= 1){
    #sp.range = rangetosparse(sp.name = sp.name, poly_all, to_mask = T, mask = r.inland)
    sp.range = terra::rasterize(vect(poly_all), rast(r.template), touches = T, background = 0)
    sp.range = terra::mosaic(sp.range, r.inland, fun = "min")
  } else if(nrow(poly_all) == 0){
    sp.range = r.inland
    sp.range = terra::classify(sp.range, matrix(c(0,1,0), ncol= 3, byrow = T),
                               include.lowest = T, right = NA)
  }
  ## Step 3: Refine by DEM/Depth  ----
  ## reclassify to 1 if DEM within range - 0 if outside
  lim.low = sp.meta$ElevationLower.limit[1]
  lim.upp = sp.meta$ElevationUpper.limit[1]
  m.DEMDEP = as.numeric(lim.upp >= DEM_min & lim.low <= DEM_max)
  ## Marine
  # lim.low = sp.meta$DepthLower.limit[1]
  # lim.upp = sp.meta$DepthUpper.limit[1]
  # m.DEMDEP = as.numeric(lim.upp >= DEP_min & lim.low <= DEP_max)
  
  print("Calculate AOH")
  ## Step 4: - final calculation ----
  
  if(length(Habitats)>0 & FWUnmappedAdjustment == FALSE){
    r.LC.habitat <- r.template
    values(r.LC.habitat) <- m.LC.habitat[,"TotalLandcover_FractionalCover"]
    r.LC.habitat = terra::mosaic(sp.range, r.LC.habitat, fun = "min")
  } else {
    r.LC.habitat = sp.range
  }
  
  m.AOH = list(sp.range,                       ##  = range
               r.LC.habitat,                   ##  = suitable habitat within range
               sp.range * m.DEMDEP,            ##  = suitable elevation within range
               r.LC.habitat * m.DEMDEP)        ##  = AOH as fractional coverage per cell -- note this already reverted the elev within range if no relevant habitats or unmapped FW exception
  
  
  
  ## Calculate proportion of global AOH and make adjustments where no AOH
  SumRange = terra::global(m.AOH[[1]], "sum", na.rm = T)[1,1]
  SumHabitatRange = terra::global(m.AOH[[2]], "sum", na.rm = T)[1,1]
  SumElevRange = terra::global(m.AOH[[3]], "sum", na.rm = T)[1,1]
  
  if(length(Habitats)>0 & FWUnmappedAdjustment == FALSE){
    TrueAOH = terra::global(m.AOH[[4]], "sum", na.rm = T)[1,1]
    
    if(TrueAOH > 0){
      # m.AOH = c(m.AOH,
      #           m.AOH[[4]]/TrueAOH)
      
      n = c(n,"")
      SumAOH = TrueAOH
      
    } else {  ## i.e if TrueAOH = 0 
      if(SumHabitatRange > 0 & SumElevRange == 0){ ## no elevation within range but there is some habitat
        m.AOH[[4]] <- m.AOH[[2]] # -> Adjusted AOH = habitat within range only
        n = c(n,"AOH reverted to landcover within range")
        
      } else if(SumElevRange > 0 & SumHabitatRange == 0){ ## no habitat within range but there is some elevation 
        m.AOH[[4]] <- m.AOH[[3]] # -> Adjusted AOH = elevation within range only
        n = c(n,"AOH reverted to elevation within range")
        
      } else { ## Neither habitat or elevation OR do not coincide
        m.AOH[[4]] <- m.AOH[[1]] # -> Adjusted AOH = range
        n = c(n,"AOH reverted to range")
      }
      SumAOH = sum(values(m.AOH[[4]]), na.rm = T) ## update sum of AOH
      # m.AOH = c(m.AOH,
      #           m.AOH[[4]]/SumAOH)  ## Each cell as a proportion of species whole AOH
      
    }
  } else { ## i.e if length(habitats) == 0 or FW unmapped habitats for freshwater groups
    if(SumElevRange >0){
      SumAOH = SumElevRange ## no further adjustment
      n = c(n,"AOH reverted to depth within range")  ## suitable habitat already taken to be all range
    } else {
      m.AOH[[4]] <- m.AOH[[1]] # -> Adjusted AOH = whole range
      n = c(n,"AOH reverted to range")
      SumAOH = SumRange
    }
    if(FWUnmappedAdjustment == TRUE){
      TrueAOH = NA
    } else if(length(Habitats) == 0){
      TrueAOH = 0
    }
  }
  
  print(Sys.time() - s)
  
  ## Export list ---
  out = c(m.AOH,
          paste(n, collapse = ";"),
          TrueAOH,
          SumAOH,
          SumElevRange,
          SumHabitatRange,
          SumRange)
  names(out) <- c("range","Habitat_range", "DEM_range","AOH",
                  "notes", "TrueAOH", "SumAOH", "SumElevRange", "SumHabitatRange", "SumRange")
  return(out)
}

# AOH.out = calculate.AOH(sp.name = species[2],
#                          species_meta = species_meta) ## to test

##  3: Calculate AOH ----

print("setup output directories if haven't already")
if(!dir.exists("output_AOH/UnifiedAOH_Inland/map_prevalence")) {
  dir.create("output_AOH/UnifiedAOH_Inland/map_prevalence", recursive = T)
}
if(!dir.exists(paste0("output_AOH/UnifiedAOH_Inland/AOH/", batch.name))){
  dir.create(paste0("output_AOH/UnifiedAOH_Inland/AOH/", batch.name), recursive = T)
}
if(!dir.exists(paste0("output_AOH/UnifiedAOH_Inland/Range/", batch.name))){
  dir.create(paste0("output_AOH/UnifiedAOH_Inland/Range/", batch.name), recursive = T)
}

## continue from end of last run if necessary
if(file.exists(paste0("output_AOH/UnifiedAOH_Inland/map_prevalence/", batch.name, "_Inland_MapPrevalence.csv"))){
  map_prevalence = read.csv(file = paste0("output_AOH/UnifiedAOH_Inland/map_prevalence/", batch.name, "_Inland_MapPrevalence.csv"))[,-1]
  from = length(unique(map_prevalence[, 1])) + 1
} else {
  from = 1
}


print("Run function and export output")
print(from)


for(i in from:length(species)){
  print(paste0("Starting species: ", species[i]))
  TaxID = unique(species_meta[species_meta$scientificName == species[i], "TaxonID"])
  assessID = unique(species_meta[species_meta$scientificName == species[i], "assessmentId"])
  
  AOH.out = calculate.AOH(sp.name = species[i], 
                          species_meta = species_meta) 
  
  
  ## Export Fractional Cover AOH raster per species
  writeRaster(AOH.out[["AOH"]], paste0("output_AOH/UnifiedAOH_Inland/AOH/", batch.name, "/",
                                       paste(TaxID, assessID, species[i], sep = "_"), ".tif"),
              overwrite = T)
  ## Export Range raster per species
  writeRaster(AOH.out[["range"]], paste0("output_AOH/UnifiedAOH_Inland/Range/", batch.name, "/",
                                         paste(TaxID, assessID, species[i], sep = "_"), ".tif"),
              overwrite = T)
  
  ## Map prevalence ----
  newdat_mp = data.frame(species = species[i],
                         TaxonID = TaxID,
                         range_all = AOH.out[["SumRange"]],
                         TrueAOH = AOH.out[["TrueAOH"]],
                         Habitat_range = AOH.out[["SumHabitatRange"]],
                         DEM_range = AOH.out[["SumElevRange"]],
                         AOH =  AOH.out[["SumAOH"]]) %>%
    mutate(prevalence = AOH/range_all,
           notes = AOH.out[["notes"]])
  print(newdat_mp)
  
  if(file.exists(paste0("output_AOH/UnifiedAOH_Inland/map_prevalence/", batch.name, "_Inland_MapPrevalence.csv"))){
    map_prevalence = read.csv(file = paste0("output_AOH/UnifiedAOH_Inland/map_prevalence/", batch.name, "_Inland_MapPrevalence.csv")) %>% distinct()
    map_prevalence = rbind(map_prevalence,
                           newdat_mp)
  } else {
    map_prevalence = newdat_mp
  }
  
  ## Save ----
  write.csv(map_prevalence, 
            paste0("output_AOH/UnifiedAOH_Inland/map_prevalence/", batch.name, "_Inland_MapPrevalence.csv"),
            row.names = F)
  
  # track progress
  print(paste0(i," completed: ", species[i]))
  gc()
}
}
