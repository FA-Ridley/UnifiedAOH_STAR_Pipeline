
## Calculate STAR - per cell - unified ----

## last updated: 28.08.2026

## unified STAR --
library(tidyverse)
library(terra)
library(Matrix)
library(data.table)

#setwd("UnifiedSTAR") ## if needed (e.g. on for HPC container) - if working in R project working directory will be set automatically to the project directory
source("Rscripts/Function_GeoSTAR.R")

## 0: Setup ----

options(scipen= 999, digits = 20)

## 0.1 Setup output directories ----
## Within test here - otherwise for all batches
dissagregations = c("ByTaxGroup", "ByThreat")
subsets = c("Unified", "Marine", "Inland")
outputTypes = c("sparseMs", "rasters")

diss = dissagregations[2]

for(subset in subsets){
  
  out.path = "output_STAR/STAR1km"
  out.path = paste(out.path, diss, subset, sep = "/")
  
  print(out.path)

if(!dir.exists(out.path)){dir.create(out.path, recursive = TRUE)}
for(outType in outputTypes){
  if(!dir.exists(paste(out.path, outType, sep = "/"))){
    dir.create(paste(out.path, outType, sep = "/"),
               recursive = T)
  }
}
rm(outType)


## 1. Inputs ----

## 1.1. AOH totals -  unified map prevalence created in '1.3 Unify AOH.R' ----
f.mp = list.files("output_AOH/UnifiedAOH", ".csv$", full.names = T)
f.mp = f.mp[!str_detect(f.mp, "test|FilteringandFilepaths|Criteria")]
d.AOH <- rbindlist(lapply(f.mp, read.csv))  %>%  ## 
  left_join(read.csv("output_AOH/UnifiedAOH/mp_combined_withUnifiedFilteringandFilepaths_allSpecies.csv") %>% 
              select(TaxonID, include_inland, include_marine, marine_range_all, inland_range_all))
rm(f.mp)

## Check number of species that don't fit inclusion criteria on either track
print(d.AOH[which(d.AOH$include_inland == FALSE & d.AOH$include_marine == FALSE),]) ## none - good! these should not have had unified AOH maps generated
## Check components don't appear to be included where there's 0 AOH
print(d.AOH %>% filter(include_marine == FALSE & SumMarineAOH != 0)) ## none
print(d.AOH %>% filter(include_inland == FALSE & SumInlandAOH != 0)) ## none


print(paste0(
  "species with unified AOH: ",
  nrow(d.AOH)))


## 1.2. d.STAR scores per threat per species ----
d.STAR <- read.csv("output_STAR/STAR_UnifiedRLv2025-2_Global_speciesthreat.csv", 
                   colClasses = c("code" = "character", "CodeLevel2" = "character"))[,-1] %>% 
  select(c(assessmentId, TaxonID, code:redlistCategory, className:familyName, group, STAR)) %>% 
  filter(TaxonID %in% d.AOH$TaxonID) %>% 
  left_join(d.AOH, by = "TaxonID")

## Check input meta-data --
## check numbers of species match 
length(unique(d.STAR$TaxonID))
rm(d.AOH)

## check for species with 0 AOH
d.STAR <- d.STAR %>% filter(include_inland | include_marine)
## Exclude Mangroves and Seagrasses
d.STAR <- d.STAR %>% filter(group != "Mangroves and seagrasses")

print(paste0(
  "species included in unified STAR: ",
  nrow(d.STAR %>% select(scientificName) %>% distinct())))
d.STAR %>% filter(UnifiedAOH == 0) # none


## 1.3. AOH files and assign filepaths to species ----
## always do again as files may have moved and flexibility to test on different subsets
f.uni = list.files("output_AOH/UnifiedAOH", ".tif$", recursive = T, full.names = T)
f.uni = f.uni[!str_detect(f.uni, "AOH/test")]
print(f.uni[1:5])
f.inl = list.files("output_AOH/UnifiedAOH_Inland/AOH", ".tif$", recursive = T, full.names = T)
f.inl = f.inl[!str_detect(f.inl, "AOH/test")]
print(f.inl[1:5])
f.mar = list.files("output_AOH/UnifiedAOH_Marine/AOH", ".tif$", recursive = T, full.names = T)
f.mar = f.mar[!str_detect(f.mar, "AOH/test")]
print(f.mar[1:5])

f.AOH <- data.frame(filepath_unified = f.uni) %>% 
  mutate(filename = str_split_i(f.uni, "/",  length(str_split_1(f.uni[1], "/"))),   ## note: position in filepath must be flexible as full filepath will change
         TaxonID = as.numeric(str_extract(filename, "[0-9]+"))) %>% 
  left_join(data.frame(filepath_inland = f.inl) %>% 
              mutate(filename = str_split_i(f.inl, "/",  length(str_split_1(f.inl[1], "/"))),
                     TaxonID = as.numeric(str_extract(filename, "[0-9]+")))) %>% 
  left_join(data.frame(filepath_marine = f.mar) %>% 
              mutate(filename = str_split_i(f.mar, "/",  length(str_split_1(f.mar[1], "/"))),
                     TaxonID = as.numeric(str_extract(filename, "[0-9]+")))) %>% 
  filter(TaxonID %in% d.STAR$TaxonID)
#rm(f.uni, f.inl, f.mar)

print(head(f.AOH))

## check all batches matched correctly
print(head(f.AOH %>% group_by(TaxonID) %>% 
             mutate(n = n()) %>% filter(n>2)))

d.STAR <- d.STAR %>% 
  left_join(f.AOH)
rm(f.AOH)

## check all files present and assigned
print(nrow(d.STAR %>% filter(is.na(filepath_marine)) %>% distinct(TaxonID)))
print(nrow(d.STAR %>% filter(is.na(filepath_inland)) %>% distinct(TaxonID)))
print(nrow(d.STAR %>% filter(is.na(filepath_unified)) %>% distinct(TaxonID)))

d.STAR <- d.STAR %>% filter(!is.na(filepath_unified))

## 1.4 raster template/mask ----
r.inland <- rast("../AOH_ProcessedInputs/Mask_FractionInland_CGLS100GLWDv2.tif")
r.marine <- 1 - r.inland
r.unified = r.inland + r.marine

r.template = r.unified  ## ** not currently being used - may want to change if not calculating relative to global unified AOH
rm(r.inland, r.marine, r.unified)



d.STAR_all <- d.STAR ## checkpoint
## to re-load 
# d.STAR <- d.STAR_all

## 1. subset-specific filtering and assign AOH_filepath and totalAOH to be used
if(subset == "Unified"){
  d.STAR <- d.STAR %>% 
    filter(include_marine == TRUE | include_inland == TRUE) %>% 
    mutate(AOH_filepath = filepath_unified,
           totalAOH = UnifiedAOH) # ** change this if wanting to calculate as proportion of realm specific AOH
} else if(subset == "Marine"){
  d.STAR <- d.STAR %>% 
    filter(include_marine == TRUE) %>% 
    mutate(AOH_filepath = filepath_marine,
           totalAOH = UnifiedAOH) # ** change this if wanting to calculate as proportion of realm specific AOH
} else if(subset == "Inland"){
  d.STAR <- d.STAR %>% 
    filter(include_inland == TRUE) %>%
    mutate(AOH_filepath = filepath_inland,
           totalAOH = UnifiedAOH) # ** change this if wanting to calculate as proportion of realm specific AOH
} else if(subset == "Freshwater"){
  d.STAR <- d.STAR %>% 
    filter(include_inland == TRUE,
           group %in% c("Freshwater crabs, crayfish and shrimp", "Freshwater fish", "Marine-Freshwater fish", "Odonate", "Sharks, Rays & Chimaeras")) %>%
    mutate(AOH_filepath = filepath_inland,
           totalAOH = UnifiedAOH) # ** change this if wanting to calculate as proportion of realm specific AOH
} else if(subset == "Terrestrial"){
  d.STAR <- d.STAR %>% 
    filter(include_inland == TRUE,
           group %in% c("Amphibian", "Bird",  "Mammal", "Reptile")) %>%
    mutate(AOH_filepath = filepath_inland,
           totalAOH = UnifiedAOH) # ** change this if wanting to calculate as proportion of realm specific AOH
}

## 2. Summarise scores and get groups ----
if(diss == "ByTaxGroup"){
  ## Summarise scores
  d.STAR = d.STAR  %>% 
    mutate(group = case_when(
      group == "Bird" & orderName == "CHARADRIIFORMES" ~ "Bird_charadriifromes",
      group == "Bird" & orderName == "PROCELLARIIFORMES" ~ paste("Bird_PROCELLARIIFORMES", familyName, sep = "_"),
      group == "Bird" & orderName == "PASSERIFORMES" ~ "Bird_passerine",
      group == "Bird" & !orderName %in% c("PROCELLARIIFORMES", "CHARADRIIFORMES", "PASSERIFORMES")~ "Bird_other",
      TRUE ~ group)) %>% 
    group_by(assessmentId, TaxonID, scientificName, group, AOH_filepath, totalAOH)  %>%
    summarise(STAR = sum(STAR)) %>% ungroup()
  print(head(d.STAR))
  ## Get groups
  t = d.STAR %>% group_by(TaxonID, group,totalAOH) %>% 
    summarise(STAR = sum(STAR)) %>%  ungroup() %>% ## sum across threats
    group_by(group) %>% 
    summarise(n.species= n(),sumAOH = sum(totalAOH), STAR = sum(STAR)) %>% 
    arrange(n.species)
  print(t)
  
  
  write.csv(d.STAR, paste(out.path,
                          "species_meta.csv", sep = "/"))
  write.csv(t, paste(out.path,
                     "t_n.SpeciesSTAR_perGroup.csv", sep = "/"))
  
  ## ---------------------------------------------------------- ##
  
} else if(diss == "ByThreat") {
  ## Summarise scores
  d.STAR = d.STAR  %>% 
    ungroup() %>% 
    mutate(CodeLevel2 = str_extract(code, "[0-9]+.[0-9]+")) %>% 
    group_by(assessmentId, TaxonID, scientificName, CodeLevel2, AOH_filepath, totalAOH)  %>%
    summarise(STAR = sum(STAR)) %>% ungroup() %>% 
    rename(group = CodeLevel2)
  print(head(d.STAR))
  ## Get groups
  t = d.STAR %>% group_by(group)  %>% 
    summarise(n.species= n(), sumAOH = sum(totalAOH), STAR = sum(STAR)) %>% 
    arrange(n.species) 
  print(t)
  
  write.csv(d.STAR, paste(out.path,
                          "species_meta.csv", sep = "/"))
  write.csv(t, paste(out.path,
                     "t_n.SpeciesSTAR_perGroup.csv", sep = "/"))
}
## **

## 2.  Run function ----
## ** LOOP ----
from = 1
to = nrow(t)
## ** Options to split up batches

## If ByThreat & single batch for greatest threat & n.species > 5000
##    batch further using taxonomic groupings
if(from == nrow(t) & diss == "ByThreat" & t$n.species[from] > 5000) {
  group1 = t$group[from]
  t = d.STAR %>% 
    filter(group == group1) %>% 
    mutate(group = paste(group,Taxgroup,sep = "_")) %>% 
    group_by(group)  %>% 
    summarise(n.species= n(), sumAOH = sum(totalAOH), STAR = sum(STAR)) %>% 
    arrange(n.species) 
  write.csv(t,
            paste(out.path,
                  paste0("t_n.SpeciesSTAR_perGroup", group1, ".csv"),
                  sep = "/"))
  ## make sure same grouping system used in data
  d.STAR <- d.STAR %>% 
    mutate(group = paste(group,Taxgroup,sep = "_"))
  
  ## Reset batches based on new grouping table
  from = 1
  to = nrow(t)
  marker = TRUE
} else {marker = FALSE}

gc() ## keep memory use down to test locally

for(i in from:to){ 
  filename = t$group[i]
  ## Skip groups already generated
  if(!file.exists(paste0(paste(out.path, "rasters", sep = "/"),
                         "/",
                         filename, ".tif"))){
    print(t$group[i])
    
    ## 2.1 - Subset scores ----
    s = Sys.time()
    scores.tmp <- d.STAR[d.STAR$group == t$group[i],]
    
    ## 2.2 Pre-process matrices of species of each group ----
    l = nrow(scores.tmp)
    # if(l > 50){ ## for testing locally
    #   l = 50
    # }
    print(l)
    l.STAR <- lapply(c(1:l), CalculateSTAR_perCell, 
                     scores = scores.tmp,
                     input_filetype = ".tif",
                     out = "m.STAR")
    
    ## 2.3 convert from list to one matrix of multiple species ----
    if(diss == "ByThreat"){
      ## initialize
      m.STAR <- l.STAR[[1]]
      if(t$group[i] %in% c("5.4", "11.1", "9.1", "9.2")){
        x = 50} else {
          x = 1000}    ## Rule applied to pre-empt which threats will fail due to high density 
      ## iterativly combine
      if(length(l.STAR)>1){
        for(j in 2:length(l.STAR)){
          m.STAR <- cbind(m.STAR, l.STAR[[j]])
          if(j < length(l.STAR) & j/x == round(j/x, 0)){
            m.STAR <- Matrix(matrix(rowSums(m.STAR, na.rm = T), ncol= 1), sparse = TRUE) # sum STAR scores to reduce number of non-zero values and size of matrix
            print(paste0("STAR summed by factor. x = ", x, ", j = ", j))
          }
        }
      }
      ## final sum
      m.STAR <- Matrix(matrix(rowSums(m.STAR, na.rm = T), ncol= 1), sparse = TRUE)
      colnames(m.STAR) <- paste0("TotalSTARt_", t$group[i])
      
    } else{ ##i.e 'ByTaxGroup'
      m.STAR <- l.STAR[[1]]
      if(length(l.STAR)>1){
        for(j in 2:length(l.STAR)){
          m.STAR <- cbind(m.STAR, l.STAR[[j]])
        }
      }
    }
    
    rm(l.STAR)
    
    print(head(m.STAR))
    print(colnames(m.STAR))
    print(paste0(paste(out.path, "sparseMs", sep = "/"), "/",
                 paste0(filename,".RData")))
    save(m.STAR,
         file = paste0(paste(out.path, "sparseMs", sep = "/"), "/",
                       paste0(filename,".RData")))
    
    ## 2.4 sum across species to get totals per group (e.g. taxa/threat) ----
    gc()
    if(length(colnames(m.STAR))>1){
      r.STAR <- rast(r.template, vals = rowSums(m.STAR))
    } else{
      r.STAR <- rast(r.template, vals = m.STAR[,1])
    }
    
    names(r.STAR) <- filename
    sumSTAR = as.numeric(terra::global(r.STAR, "sum", na.rm = T))
    print(sumSTAR)
    print(all.equal(sumSTAR, t[i,]$STAR))
    writeRaster(r.STAR,
                paste0(paste(out.path, "rasters", sep = "/"), "/",
                       paste0(filename,".tif")), overwrite = T)
    
    e = Sys.time()
    print(e-s)
  } else {print(paste0(paste0(paste(out.path, "rasters", sep = "/"), "/",
                              paste0(filename,".tif")),
                       " - exists"))}
}

## If ByThreat & single batch for greatest threat & n.species > 5000 - check and combine
##    Sums all rasters that were broken down into taxonomic groups -- this was only done for the single largest threat -- note this will need to be changed if more broken down
if(marker) {
  print(marker)
  f.STAR = list.files(out.path, ".tif$", full.names = T, recursive = T)
  f.STAR = f.STAR[str_detect(f.STAR, "/[0-9].[0-9]_.*.tif$")]
  print(f.STAR)
  r.STAR = rast(lapply(f.STAR, rast))
  r.STAR = terra::app(r.STAR, "sum")
  threat = unique(str_extract(f.STAR, "(?<=rasters/)[0-9].[0-9](?=_.*.tif$)"))
  print(paste(out.path,
              "rasters",
              paste0(threat, ".tif"),
              sep = "/"))
  writeRaster(r.STAR,
              paste(out.path,
                    "rasters",
                    paste0(threat, ".tif"),
                    sep = "/"))
}
}