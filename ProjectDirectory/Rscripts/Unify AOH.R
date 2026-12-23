

### Unified AOH - combine marine and inland AOH into unified AOH --
## This script:
### 1. Reads in map prevalence data 
### 2. Assigns existing marine filepath and existing inland filepath -- checking for duplicates
### 3. Consolidates the species filtering -- assign marine_track == TRUE/FALSE and inland_track == TRUE/FALSE for which tracks to include
###### marine_track == FALSE if species is exclusively associated with inland systems or if no mapped marine habitats (including unknown)
###### inland_track == TRUE if species is exclusively associated with marine system or if only habitats are neritic, pelagic, or deep ocean (classes 9, 10, and 11) - Excluding estuaries!!
### 4. Checks for missing track-specific maps for the species
### 5. Combines the relevant track-specific maps 

### Run unified AOH for individual batches
batches = c("amph1", "amph2", "amph3", "amph4", "amph5", "amph6",
            "bird1", "bird2", "bird3", "bird4", "bird5",
            "mam1", "mam2", "mam3", "mam4", 
            "rept1", "rept2", "rept3", "rept4", "rept5",
            "FWFish1", "FWFish2", "FWFish3", "FWFish4", "FWFish5", "FWFish6",
            "FWDec1", "FWOdo1",
            "MFish1", "MFish2", "MFish3", "MFish4",
            "ShRaChi1", "ShRaChi2", "ShRaChi3", "ShRaChi4",
            "corals", "MOther", "MFFish",
            "test") ## test = random sample of birds that occur in marine and either FW or T systems

batch.name = batch.name

library(tidyverse)
library(terra)
library(data.table)

terraOptions(datatype = "FLT8S")
options(scipen = 999, digits = 20) # just affects presentation but allows to see small differences due to floating point

#setwd(getwd()) ## Working directory is project directory containing WorkingData and output directories created in earlier parts of the workflow - RawData and AOHProcessedInputs in direct parent folder
#setwd("UnifiedSTAR") ## for HPC container, working directory must be the parent folder and then change to project directory

## Taxon Ids for the species names needing to correct (doesn't need to be batch-specific, only IDs within the batch will be maintained)

## Species meta data --
species_meta <- read.csv("WorkingData/2025-2_Unified_habitatData.csv",
                         as.is = T,
                         colClasses = c("Habitat_present"="character",
                                        "RLcode" = "factor",
                                        "RLStatus" = "factor",
                                        "group" = "factor"), 
                         stringsAsFactors = FALSE, encoding = "UTF-8")[,-1]
species_meta$scientificName <- iconv(species_meta$scientificName, from = "UTF-8", to = "ASCII//TRANSLIT")


## 1. Read in and combine map prevalence data for each part ----
## if not done already - note if wrong, incorrect/OLD .csv will need to be deleted
if(!file.exists("output_AOH/UnifiedAOH/mp_combined_withUnifiedFilteringandFilepaths_allSpecies.csv")){
  
  if(!dir.exists("output_AOH/UnifiedAOH")){dir.create("output_AOH/UnifiedAOH", recursive = T)}
  
  ## List AOH files
  ## Inland
  f.AOH_Inland <- list.files("output_AOH/UnifiedAOH_Inland/AOH", ".tif$", recursive = T, full.names = T)
  f.AOH_Inland <- f.AOH_Inland[!str_detect(f.AOH_Inland, "AOH/test/")] ## either restrict to test batch or remove test batch to avoid duplicates
  f.AOH_Inland_names = str_split_i(f.AOH_Inland, "/",
                                   length(str_split_1(f.AOH_Inland[1], "/")))
  print(length(f.AOH_Inland))
  print(length(unique(f.AOH_Inland_names)))
  
  ## Marine
  f.AOH_Marine <- list.files("output_AOH/UnifiedAOH_Marine/AOH", ".tif$", recursive = T, full.names = T)
  f.AOH_Marine <- f.AOH_Marine[!str_detect(f.AOH_Marine, "AOH/test/")] ## either restrict to test batch or remove test batch to avoid duplicates
  f.AOH_Marine_names = str_split_i(f.AOH_Marine, "/",
                                   length(str_split_1(f.AOH_Marine[1], "/")))
  print(length(f.AOH_Marine))
  print(length(unique(f.AOH_Marine_names)))
  
  ## Map prevalence data
  ## marine
  l.mp_marine <- list.files("output_AOH/UnifiedAOH_Marine/map_prevalence", full.names = T, recursive = T)
  l.mp_marine <- l.mp_marine[!str_detect(l.mp_marine, "test")] ## either restrict to to or exclude test batch
  mp_marine <- rbindlist(lapply(l.mp_marine, read.csv))
  colnames(mp_marine)[3:9] <- paste0("marine_", colnames(mp_marine)[3:9])
  
  ## inland
  l.mp_inland <- list.files("output_AOH/UnifiedAOH_Inland/map_prevalence", full.names = T, recursive = T)
  l.mp_inland <- l.mp_inland[!str_detect(l.mp_inland, "test")] ## either restrict to to or exclude test batch
  mp_inland <- rbindlist(lapply(l.mp_inland, read.csv))
  colnames(mp_inland)[3:9] <- paste0("inland_", colnames(mp_inland)[3:9])
  
  mp <- mp_inland %>% distinct() %>% 
    full_join(mp_marine %>% distinct()) %>% 
    mutate(inland_notes = ifelse(is.na(inland_notes), "", inland_notes),
           marine_notes = ifelse(is.na(marine_notes), "", marine_notes)) ## confirmed that for these the final AOH = true AOH
  
  summary(as.factor(mp$marine_notes))
  summary(as.factor(mp$inland_notes))
  
  nrow(mp)
  length(unique(mp$species)) ## should be the same
  
  
  ## 2. Add AOH filepaths
  ## function to search AOH filelist for a provided taxonID
  getFilepath <- function(x = mp$TaxonID[1], 
                          fileList = f.AOH_Inland,  ## full file paths
                          nameList = f.AOH_Inland_names){  ## file names 
    #print(x)
    ID = str_extract(nameList, "^[0-9]+")
    Filename = fileList[which(ID == x)]
    if(length(Filename) == 0){
      return(NA)
    } else if(length(Filename)==1){
      return(Filename)
    } else if(length(Filename)>1){
      print(paste0(Filename, collapse = ";"))
      return(paste0(Filename, collapse = ";"))
    }
  }
  
  
  
  ## Add filepath next to other track-specific data
  mp$InlandAOH_filepath = unlist(lapply(mp$TaxonID,
                                        getFilepath,
                                        fileList = f.AOH_Inland,
                                        nameList = f.AOH_Inland_names))
  mp$MarineAOH_filepath = unlist(lapply(mp$TaxonID,
                                        getFilepath,
                                        fileList = f.AOH_Marine,
                                        nameList = f.AOH_Marine_names))
  print(mp$MarineAOH_filepath[1:10])
  print(mp$InlandAOH_filepath[1:10])
  
  
  
  ## 3. Use system and habitat coding to determine which species should have which tracks represented in their unified AOH ----
  ## load in crosswalk to get lists of mapped habitats
  Xwalk <- read.csv("../AOH_ProcessedInputs/crosswalk_unified_long.csv", colClasses = "character") %>% 
    filter(name != "MaskOnly")
  marineHabitats_mapped <- c(unique(Xwalk[which(Xwalk$Pipeline == "marine"),"code"]), 
                             "18", "17") ## append 18 == 'unknown' and 17 == 'Other'
  
  ## Neritic, pelagic and deep ocean exclusive species
  ## first get species remaining when these habitats removed
  SubTidalExclusiveSp <- species_meta %>% 
    filter(!Habitat_present %in% c(9,paste(9,1:9, sep = ".")) | str_detect(Habitat_present, "^10|^11")) 
  SubTidalExclusiveSp <- species_meta %>% 
    filter(!TaxonID %in% SubTidalExclusiveSp$TaxonID)
  summary(as.factor(SubTidalExclusiveSp$group))
  
  
  ## Reminder of the rules
  ### 3. Consolidates the species filtering -- assign marine_track == TRUE/FALSE and inland_track == TRUE/FALSE for which tracks to include
  ###### marine_track == FALSE if species is exclusively associated with inland systems ...
  ######                       or if no mapped marine habitats (including unknown or other)
  ###### inland_track == FALSE if species is exclusively associated with marine system ...
  ######                   or if only habitats are neritic, pelagic, or deep ocean (classes 9 [apart from 9.10 estuaries], 10, and 11)
  
  include_marine <- species_meta %>% 
    filter(biome_marine == TRUE,
           Habitat_present %in% marineHabitats_mapped) %>% 
    select(!Habitat_present) %>% distinct()
  
  include_inland <- species_meta %>% 
    filter(biome_freshwater == TRUE | biome_terrestrial == TRUE) %>% 
    filter(!TaxonID %in% SubTidalExclusiveSp$TaxonID)
  
  mp <- mp %>% 
    mutate(include_inland = ifelse(TaxonID %in% include_inland$TaxonID, TRUE, FALSE),
           include_marine = ifelse(TaxonID %in% include_marine$TaxonID, TRUE, FALSE))
  
  
  ## check for species where both are FALSE - i.e don't meet criteria for either track
  mp %>% filter(include_marine == FALSE & include_inland == FALSE) ## 3! All intertidal but only marine system 
  
  ## 4. Check for missing maps where track == TRUE ----
  mp = mp %>% 
    mutate(missingInlandMap = ifelse(include_inland == TRUE & is.na(InlandAOH_filepath), TRUE, FALSE),
           missingMarineMap = ifelse(include_marine == TRUE & is.na(MarineAOH_filepath), TRUE, FALSE))
  ## inland
  summary(as.factor(mp$missingInlandMap)) #0 TRUE! all present and accounted for!
  ## marine
  summary(as.factor(mp$missingMarineMap)) #1 - Odonate
  mp %>% filter(missingMarineMap == TRUE) ## - check if has inland AOH - it does
  ## Exclude marine AOH for this species from unified AOH ----
  mp$include_marine[which(mp$species == "Orthetrum poecilops")] <- FALSE
  mp$missingMarineMap[which(mp$species == "Orthetrum poecilops")] <- FALSE
  
  ## Remove inland_AOH for Emperor penguin - error ----
  mp$include_inland[which(mp$species == "Aptenodytes forsteri")] <- FALSE
  
  ## Get batch names from filepaths to save unified AOH in same file structure ----
  mp = mp %>% 
    mutate(batch_inland = str_split_i(InlandAOH_filepath, "/", 
                                      length(str_split_1(f.AOH_Inland[1], "/"))-1),
           batch_marine = str_split_i(MarineAOH_filepath, "/", 
                                      length(str_split_1(f.AOH_Marine[1], "/"))-1),
           batch = ifelse(!is.na(batch_inland), batch_inland,
                          ifelse(!is.na(batch_marine), batch_marine,
                                 NA)))
  mp[is.na(mp$batch),] ## none -
  summary(as.factor(mp$batch))
  
  write.csv(mp, "output_AOH/UnifiedAOH/mp_withUnifiedCriteria.csv", row.names = F)
  
  
  ## check for 0 AOH where component is to be included ----
  print("0 AOH where inlcude_component == TRUE")
  print("inland")
  print(nrow(mp %>% filter(include_inland & inland_AOH == 0)))
  print(mp %>% filter(include_inland & inland_AOH == 0))
  print("marine")
  print(nrow(mp %>% filter(include_marine & marine_AOH == 0))) #4
  print(mp %>% filter(include_marine & marine_AOH == 0))
  
  ## If zero, AOH component is excluded - because of adjustments this should only be where range does not intersect relevant realm - what about if map is missing
  mp <- mp %>% 
    mutate(include_inland = ifelse(inland_AOH == 0 | is.na(inland_AOH), FALSE, include_inland),
           include_marine = ifelse(marine_AOH == 0 | is.na(marine_AOH), FALSE, include_marine))
  
  ## If component is to be excluded, make AOH 0 for that component
  mp <- mp %>% 
    mutate(inland_AOH = ifelse(include_inland, inland_AOH, 0),
           marine_AOH = ifelse(include_marine, marine_AOH, 0))
  
  write.csv(mp, "output_AOH/UnifiedAOH/mp_combined_withUnifiedFilteringandFilepaths_allSpecies.csv", row.names = F)
} else{
  mp <- read.csv("output_AOH/UnifiedAOH/mp_combined_withUnifiedFilteringandFilepaths_allSpecies.csv")
}

## explore
summary(mp$include_inland)
summary(mp$include_marine)

mp %>% filter(!include_marine & !include_inland) #  6 species
# 1 inland but no inland range, 3 marine fish with no marine habitats, 2 marine fish with no marine range


## FUNCTION: UnifyAOH ----
##   1. Create output directory if not already made
##   2. Sum together available maps
##   3. save in same file structure

## Raster template/mask ----
r.inland <- rast("../AOH_ProcessedInputs/Mask_FractionInland_CGLS100GLWDv2.tif")
r.marine <- 1 - r.inland
r.template = r.inland + r.marine
rm(r.inland,r.marine)


## input = table of inclusion conditions and filepaths
## x = row number
UnifyAOH <- function(x = 2){
  to_combine <- list()
  n = c()
  
  print(mp[x,] %>% select(TaxonID, species, batch, include_inland, include_marine, inland_AOH, marine_AOH))
  UnifiedExpected  = sum(mp[x,]$inland_AOH + mp[x,]$marine_AOH, na.rm = T)
  #print(UnifiedExpected)
  
  ## Inland
  if(mp$include_inland[x] & !is.na(mp$InlandAOH_filepath[x])){
    r_inl = rast(mp$InlandAOH_filepath[x])  ## read in raster
    r_inl = terra::classify(r_inl, matrix(c(NA,0), ncol = 2,byrow = T))
    r_inl <- terra::crop(r_inl, r.template, extend = T, mask = T) ## crop to unified extent
    
    ## save and check AOH 
    sumInlandAOH = as.numeric(terra::global(r_inl, "sum", na.rm = T)[1,1]) ## sum AOH remaining
    CheckAOHSums_Inland = all.equal(sumInlandAOH,
                                    as.numeric(mp[x,]$inland_AOH)) ## check difference in AOH
    print(CheckAOHSums_Inland)
    print(mp[x,]$inland_AOH)
    print(sumInlandAOH)
    to_combine <- append(to_combine, r_inl)
    
  } else if(mp$include_inland[x] & mp$missingInlandMap[x]){
    n = c(n, "Inland map missing")
    sumInlandAOH = 0
    CheckAOHSums_Inland = "NA"
  } else if(!mp$include_inland[x]){ 
    sumInlandAOH = 0
    CheckAOHSums_Inland = "NA"
  }
  
  ## Then, Marine
  if(mp$include_marine[x] & !is.na(mp$MarineAOH_filepath[x])){
    r_mar = rast(mp$MarineAOH_filepath[x])
    r_mar <- terra::crop(r_mar, r.template, extend = T, mask = T)
    
    ## save and check AOH 
    sumMarineAOH = as.numeric(terra::global(r_mar, "sum", na.rm=T))
    CheckAOHSums_Marine = all.equal(sumMarineAOH,
                                    as.numeric(mp[x,]$marine_AOH)) ## check difference in AOH
    print(CheckAOHSums_Marine)
    print(mp[x,]$marine_AOH)
    print(sumMarineAOH)
    to_combine <- append(to_combine, r_mar)
  } else if(mp$include_marine[x] & mp$missingMarineMap[x]){
    n = c(n, "Marine map missing")
    sumMarineAOH = 0
    CheckAOHSums_Marine = "NA"
  } else {
    sumMarineAOH = 0
    CheckAOHSums_Marine = "NA"
  }
  
  ## Combine
  if(length(n)==0 & mp$include_inland[x] == TRUE & mp$include_marine[x]==TRUE){ ## i.e got both maps and both maps expected
    AOHUnified <- terra::app(to_combine, "sum", na.rm = F)
    sumUnifiedAOH = as.numeric(terra::global(AOHUnified, "sum", na.rm=T))
    maxUnifiedAOH = as.numeric(terra::global(AOHUnified, "max", na.rm=T))
    ## Get binary sum - i.e count of cells where aoh is present
    AOHUnified_binary = terra::classify(AOHUnified,
                                        matrix(c(0,1,1), ncol = 3, byrow = T),
                                        include.lowest = F, right = T)
    sumAOHPresence = as.numeric(terra::global(AOHUnified_binary, "sum", na.rm=T))
    
  } else if(length(n) == 0 & mp$include_inland[x]){                     ## i.e only inland expected map expected
    AOHUnified = to_combine[[1]]
    sumUnifiedAOH = as.numeric(terra::global(AOHUnified, "sum", na.rm=T))
    maxUnifiedAOH = as.numeric(terra::global(AOHUnified, "max", na.rm=T))
    ## Get binary sum - i.e count of cells where aoh is present
    AOHUnified_binary = terra::classify(AOHUnified,
                                        matrix(c(0,1,1), ncol = 3, byrow = T),
                                        include.lowest = F, right = T)
    sumAOHPresence = as.numeric(terra::global(AOHUnified_binary, "sum", na.rm=T))
    
  } else if(length(n) == 0 & mp$include_marine[x]){                     ## i.e only marine map expected
    AOHUnified = to_combine[[1]]
    sumUnifiedAOH = as.numeric(terra::global(AOHUnified, "sum", na.rm=T))
    maxUnifiedAOH = as.numeric(terra::global(AOHUnified, "max", na.rm=T))
    ## Get binary sum - i.e count of cells where aoh is present
    AOHUnified_binary = terra::classify(AOHUnified,
                                        matrix(c(0,1,1), ncol = 3, byrow = T),
                                        include.lowest = F, right = T)
    sumAOHPresence = as.numeric(terra::global(AOHUnified_binary, "sum", na.rm=T))
    
  } else if(!mp$include_inland[x] & !mp$include_marine[x]){                 ## i.e neither component expected
    AOHUnified = rast(r.template, vals = 0)
    sumUnifiedAOH = 0
    maxUnifiedAOH = 0
    ## Get binary sum - i.e count of cells where aoh is present
    AOHUnified_binary = AOHUnified
    sumAOHPresence = 0
  } else if(length(n) > 0){                                                 ## at least one missing map
    AOHUnified = to_combine[[1]]
    sumUnifiedAOH = as.numeric(terra::global(AOHUnified, "sum", na.rm=T))
    maxUnifiedAOH = as.numeric(terra::global(AOHUnified, "max", na.rm=T))
    ## Get binary sum - i.e count of cells where aoh is present
    AOHUnified_binary = terra::classify(AOHUnified,
                                        matrix(c(0,1,1), ncol = 3, byrow = T),
                                        include.lowest = F, right = T)
    sumAOHPresence = as.numeric(terra::global(AOHUnified_binary, "sum", na.rm=T))
  }
  
  
  print(all.equal(sumUnifiedAOH, UnifiedExpected))
  print(sumUnifiedAOH)
  print(UnifiedExpected) ## Considers exclusion criteria but not cropping applied to realm-specific AOH
  print(all.equal(sumUnifiedAOH, sumInlandAOH + sumMarineAOH))
  print(sumUnifiedAOH)
  print(sumInlandAOH + sumMarineAOH) ## sums calculated after inclusion criteria and cropping
  
  
  return(list(AOHUnified = AOHUnified, 
              n=n,
              nn = length(n),
              sumUnifiedAOH = sumUnifiedAOH,
              maxUnifiedAOH = maxUnifiedAOH,
              sumAOHPresence = sumAOHPresence,
              sumInlandAOH = sumInlandAOH,
              sumMarineAOH = sumMarineAOH,
              UnifiedExpected = UnifiedExpected,
              CheckAOHSums_Inland = CheckAOHSums_Inland,
              CheckAOHSums_Marine = CheckAOHSums_Marine,
              CheckAOH_Unified_toExpected = all.equal(sumUnifiedAOH, 
                                                      UnifiedExpected),
              CheckAOH_Unified_toSummedComponents = all.equal(sumUnifiedAOH, 
                                                              sumInlandAOH + sumMarineAOH)
  ))
}


mp_all = mp
mp = mp_all %>% filter(batch == batch.name)

## create directories
if(!dir.exists(paste("output_AOH/UnifiedAOH",batch.name, sep = "/"))){
  dir.create(paste("output_AOH/UnifiedAOH",batch.name, sep = "/"),
             recursive= T)
}
if(file.exists(paste0("output_AOH/UnifiedAOH/UnifiedMapPrevalence_", batch.name,".csv"))){
  out = read.csv(paste0("output_AOH/UnifiedAOH/UnifiedMapPrevalence_", batch.name,".csv"))
  from = length(unique(out$scientificName))+1
} else {from = 1}

## run
print(from)
for(i in from:nrow(mp)){
  ## get filename
  if(!is.na(mp$InlandAOH_filepath[i])){
    filename = str_split_i(mp$InlandAOH_filepath[i], "/", 5)
  } else if(!is.na(mp$MarineAOH_filepath[i])) {
    filename = str_split_i(mp$MarineAOH_filepath[i], "/", 5)
  } else {
    filename = "NA.tif"
  }
  print(i)
  print(filename)
  
  ## run function - only if species to be included on either track --
  if(mp$include_inland[i] == TRUE | mp$include_marine[i] == TRUE){
    AOH_out = UnifyAOH(i)
    
    ## get summary data
    if(i==1){
      out = data.frame(
        TaxonID = mp$TaxonID[i],
        scientificName = mp$species[i],
        n.missingmaps = AOH_out[[3]],
        notes = paste0(AOH_out[[2]], collapse = ";"),
        UnifiedAOH = AOH_out[[4]],
        ExpectedUnifiedAOH = AOH_out[[9]],
        maxCellAOH = AOH_out[[5]],
        SumInlandAOH = AOH_out[[7]],
        SumMarineAOH = AOH_out[[8]],
        nCells_UnifiedAOH_Present = AOH_out[[6]],
        batch = mp$batch[i],
        CheckAOHSums_Inland = AOH_out[["CheckAOHSums_Inland"]],
        CheckAOHSums_Marine = AOH_out[["CheckAOHSums_Marine"]],
        CheckAOH_Unified_toExpected = AOH_out[["CheckAOH_Unified_toExpected"]],
        CheckAOH_Unified_toSummedComponents = AOH_out[["CheckAOH_Unified_toSummedComponents"]]
      )
    } else {
      out = rbind(out,
                  data.frame(
                    TaxonID = mp$TaxonID[i],
                    scientificName = mp$species[i],
                    n.missingmaps = AOH_out[[3]],
                    notes = paste0(AOH_out[[2]], collapse = ";"),
                    UnifiedAOH = AOH_out[[4]],
                    ExpectedUnifiedAOH = AOH_out[[9]],
                    maxCellAOH = AOH_out[[5]],
                    SumInlandAOH = AOH_out[[7]],
                    SumMarineAOH = AOH_out[[8]],
                    nCells_UnifiedAOH_Present = AOH_out[[6]],
                    batch = mp$batch[i],
                    CheckAOHSums_Inland = AOH_out[["CheckAOHSums_Inland"]],
                    CheckAOHSums_Marine = AOH_out[["CheckAOHSums_Marine"]],
                    CheckAOH_Unified_toExpected = AOH_out[["CheckAOH_Unified_toExpected"]],
                    CheckAOH_Unified_toSummedComponents = AOH_out[["CheckAOH_Unified_toSummedComponents"]]
                  ))
    }
    write.csv(out, 
              paste0("output_AOH/UnifiedAOH/UnifiedMapPrevalence_", batch.name,".csv"),
              row.names = F)
    print(out[nrow(out),])
    
    ## write unified raster
    writeRaster(AOH_out[[1]],
                paste("output_AOH/UnifiedAOH",
                      batch.name, 
                      filename, sep = "/"), overwrite = T,
                wopt = list(datatype = "FLT8S"))
  }
}

