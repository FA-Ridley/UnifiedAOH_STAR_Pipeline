library(tidyverse)
library(data.table)
library(openxlsx)


#################################### #
## Assemble species habitat data ----
f = list.files("../RawData/IUCNRedList_2025-2/RL_Data", "habitats.csv$", recursive = T, full.names = T)
RLhabitats <- rbindlist(lapply(f, read.csv))

## INSPECT: Species recorded to habitat L1 only where classification scheme is more specific  ----
habsL1 <- RLhabitats %>% filter(code %in% c(1:5,7:15))
summary = habsL1 %>% group_by(code) %>% summarise(n.species = n()) %>% 
  arrange(as.numeric(code))


## 1.0  prep RL data for AOH mapping ----
## 1.1 Read in unified crosswalk and check level of habitat specificity for each class --
Xwalk <- read.csv("../AOH_ProcessedInputs/crosswalk_unified_long.csv", colClasses = "character") %>% 
  filter(code != 0)

## Relevant species
sp.data <- read.csv("output_STAR/STAR_UnifiedRLv2025-2_Global_speciesthreat.csv")[,-1] %>% 
  group_by(assessmentId, TaxonID, scientificName, group, RLStatus, RLcode, biome_terrestrial, biome_freshwater, biome_marine,
           p_e, p_eW) %>% 
  summarise(STAR = sum(STAR, na.rm = T))
summary(as.factor(sp.data$group))

## pre-process habitat preferences
RLhabitats <- RLhabitats %>% 
  rename(Habitat_code = code) %>% 
  mutate(Habitat_code2 = str_extract(Habitat_code, "[0-9]+.[0-9]+"),
         Habitat_code1 = str_extract(Habitat_code, "[0-9]+"),
         Habitat_present = Habitat_code2)

## Assign level of specificity where available
unique(Xwalk$code)

## terrestrial habitats to L1 -- except for 5
RLhabitats$Habitat_present[RLhabitats$Habitat_code1 %in% c(1,2,3,4,6,7,8,16, 17, 18)] <- RLhabitats$Habitat_code1[RLhabitats$Habitat_code1 %in% c(1,2,3,4,6,7,8,16, 17, 18)]
## Any without L2 coding that should have - revert to L1 only and this will be acounted for under the crosswalk
RLhabitats$Habitat_present[is.na(RLhabitats$Habitat_present)] <- RLhabitats$Habitat_code1[is.na(RLhabitats$Habitat_present)]


## add to species data
sp.data <- sp.data %>% 
  left_join(RLhabitats %>% 
              select(scientificName, Habitat_present) %>% distinct(),
            by = "scientificName", relationship = "many-to-many")

## check numbers of habitats 
tmp = sp.data %>% dplyr::select(scientificName, Habitat_present) %>% distinct() %>% group_by(Habitat_present) %>% count() %>% 
  mutate(Habitat_present = as.numeric(Habitat_present)) %>% 
  arrange(Habitat_present) %>% 
  mutate(Habitat_present = as.character(Habitat_present))


#sp.data[is.na(sp.data$Habitat_present),] ## some missing habitat information -- treat as "unknown"
sp.data$Habitat_present[which(is.na(sp.data$Habitat_present))] <- "18" 



## Add and pre-process elevation preferences 
f  = list.files("../RawData/IUCNRedList_2025-2/RL_Data", "all_other_fields.csv$", recursive = T, full.names = T)
other <- rbindlist(lapply(f, read.csv))

sp.data <- sp.data %>% 
  left_join(other %>% dplyr::select(assessmentId, ElevationUpper.limit, ElevationLower.limit, DepthLower.limit, DepthUpper.limit), relationship = "many-to-many")
rm(other)


## Add occasional limits for birds
sp.data <- sp.data %>% 
  left_join(read.csv( "../RawData/IUCNRedList_2025-2/RL_Data/BL_Species_Elevations_2024.csv") %>% 
              select(Scientific.name, Min.extreme.altitude..m., Max.extreme.altitude..m.) %>% 
              rename(scientificName = Scientific.name,
                     Occasional.lower.elevation = Min.extreme.altitude..m.,
                     Occasional.upper.elevation = Max.extreme.altitude..m.))

sp.data[!is.na(sp.data$Occasional.lower.elevation), "ElevationLower.limit"] <- sp.data[!is.na(sp.data$Occasional.lower.elevation), "Occasional.lower.elevation"]
sp.data[!is.na(sp.data$Occasional.upper.elevation), "ElevationUpper.limit"] <- sp.data[!is.na(sp.data$Occasional.upper.elevation), "Occasional.upper.elevation"]

sp.data <- sp.data %>%  select(!c(Occasional.upper.elevation,Occasional.lower.elevation ))


## Correct depth limits
summary(sp.data$DepthLower.limit)
summary(sp.data$DepthUpper.limit)
# hist(sp.data$DepthLower.limit, n = 100)
# hist(sp.data$DepthUpper.limit, n = 100)

## range of values in GEBCO
library(terra)
DEP_min <- rast("../RawData/GEBCO/GEBCO2025_SubIce_GlobalMollweide50km_min.tif")
DEP_max <- rast("../RawData/GEBCO/GEBCO2025_SubIce_GlobalMollweide50km_max.tif")
Bathy_min = round(terra::global(DEP_min, "min", na.rm = T)[1,1],0)
Bathy_max = 0

## then make both values negative elevation - currently distance from surface
sp.data$DepthUpper.limit = 0-sp.data$DepthUpper.limit
sp.data$DepthLower.limit = 0-sp.data$DepthLower.limit

summary(sp.data$DepthLower.limit)
summary(sp.data$DepthUpper.limit)

## Correct elevation data
for(i in 1:nrow(sp.data)){
  ## Upper or lower limit missing 
  if(is.na(sp.data$DepthUpper.limit[i]) & is.na(sp.data$DepthLower.limit[i])){
    sp.data$DepthUpper.limit[i] <- Bathy_max
    sp.data$DepthLower.limit[i] <- Bathy_min
    
  } else if(is.na(sp.data$DepthUpper.limit[i])){
    sp.data$DepthUpper.limit[i] <- Bathy_max
    
  } else if(is.na(sp.data$DepthLower.limit[i])){
    sp.data$DepthLower.limit[i] <- Bathy_min
    
    ## Limits greater than range of values in Bathy    
  } else if(sp.data$DepthUpper.limit[i] > Bathy_max){
    sp.data$DepthUpper.limit[i] <- Bathy_max
    
  } else if(sp.data$DepthLower.limit[i] < Bathy_min){
    sp.data$DepthLower.limit[i] <- Bathy_min
    
    ## Lower limit higher than upper limit
  } else if(sp.data$DepthLower.limit[i] > sp.data$DepthUpper.limit[i]){
    sp.data$DepthUpper.limit[i] <- Bathy_max
    sp.data$DepthLower.limit[i] <- Bathy_min
    
    ## coded Depth range less than vertical accuracy of Bathy
  } else if((sp.data$DepthUpper.limit[i] - sp.data$DepthLower.limit[i]) < 100 ){
    depth_mid = (sp.data$DepthUpper.limit[i] + sp.data$DepthLower.limit[i])/2
    sp.data$DepthUpper.limit[i] <- depth_mid + 50
    sp.data$DepthLower.limit[i] <- depth_mid - 50
  }
}

summary(sp.data$DepthLower.limit)
summary(sp.data$DepthUpper.limit)






## based on the minimum and maximum values in FABDEM
DEM_min =-427
DEM_max = 8580

for(i in 1:nrow(sp.data)){
  ## Upper or lower limit missing 
  if(is.na(sp.data$ElevationUpper.limit[i]) & is.na(sp.data$ElevationLower.limit[i])){
    sp.data$ElevationUpper.limit[i] <- DEM_max
    sp.data$ElevationLower.limit[i] <- DEM_min
    
  } else if(is.na(sp.data$ElevationUpper.limit[i])){
    sp.data$ElevationUpper.limit[i] <- DEM_max
    
  } else if(is.na(sp.data$ElevationLower.limit[i])){
    sp.data$ElevationLower.limit[i] <- DEM_min
    
    ## Limits greater than range of values in DEM    
  } else if(sp.data$ElevationUpper.limit[i] > DEM_max){
    sp.data$ElevationUpper.limit[i] <- DEM_max
    
  } else if(sp.data$ElevationLower.limit[i] < DEM_min){
    sp.data$ElevationLower.limit[i] <- DEM_min
    
    ## Lower limit higher than upper limit
  } else if(sp.data$ElevationLower.limit[i] > sp.data$ElevationUpper.limit[i]){
    sp.data$ElevationUpper.limit[i] <- DEM_max
    sp.data$ElevationLower.limit[i] <- DEM_min
    
    ## coded elevation range less than vertical accuracy of FABDEM
  } else if((sp.data$ElevationUpper.limit[i] - sp.data$ElevationLower.limit[i]) < 12 ){
    elev_mid = (sp.data$ElevationUpper.limit[i] + sp.data$ElevationLower.limit[i])/2
    sp.data$ElevationUpper.limit[i] <- elev_mid + 6
    sp.data$ElevationLower.limit[i] <- elev_mid - 6
  }
}
# - if decapod crustacean, mollusc or fish - set elevation to maximum - i.e do not refine by elevation
for(i in 1:nrow(sp.data)){
  if(sp.data$group[i] %in% c("Freshwater crabs, crayfish and shrimp", "Freshwater fish")){
    sp.data$ElevationUpper.limit[i] <- DEM_max
    sp.data$ElevationLower.limit[i] <- DEM_min
  }
}



print(length(unique(sp.data$scientificName)))

write.csv(sp.data,"WorkingData/2025-2_Unified_habitatData.csv")


## ---------------------------------------------- --
rm(list=ls())
### check breakdowns of species habitat coding --
sp.data <- read.csv("WorkingData/2025-2_Unified_habitatData.csv",
                         as.is = T,
                         colClasses = c("Habitat_present"="character",
                                        "RLcode" = "factor",
                                        "RLStatus" = "factor",
                                        "group" = "factor"))[,-1]
summary(as.factor(sp.data$Habitat_present))

Xwalk <- read.csv("../AOH_ProcessedInputs/crosswalk_unified_long.csv", colClasses = "character") %>% 
  filter(name != "MaskOnly")


## 1. Check FW species that require exception for un-mapped wetland habitats

## Inland track
Xwalk_inland <- Xwalk %>% filter(Pipeline %in% c("freshwater", "terrestrial"))
inland_mapped = unique(Xwalk_inland$code)


## 1.1 Check number of species coded to each un-mapped wetland habitat
habs_unmappedWetland = c("5.8", "5.9", "5.17")
sp.data %>% filter(group %in% c("Freshwater crabs, crayfish and shrimp","Marine-Freshwater fish", "Freshwater fish", "Odonate",
                                "Marine fish", "Sharks, Rays & Chimaeras")) %>% count(Habitat_present) %>% 
  filter(Habitat_present %in% habs_unmappedWetland)


## Species with at least one un-mapped wetland habitat of relevant groups for full range correction
sp.data %>% filter(group %in% c("Freshwater crabs, crayfish and shrimp","Marine-Freshwater fish", "Freshwater fish", "Odonate",
                                                       "Marine fish", "Sharks, Rays & Chimaeras"),
                                          Habitat_present %in% habs_unmappedWetland) %>% 
  select(!Habitat_present) %>% distinct() %>% 
  group_by(group) %>% 
  summarise(n.species = n(), marine = sum(biome_marine), freshwater = sum(biome_freshwater), terrestrial = sum(biome_terrestrial))

## Notes: All the species coded as occurring in one of the unmapped inland wetland habitats are coded as occuring in the freshwater system - good


## 2. Of species that do not have inland habitat coding what biomes are they associated with
sp.data %>% filter(!TaxonID %in% as.data.frame(sp.data %>% filter(Habitat_present %in% inland_mapped))$TaxonID) %>% 
  select(!Habitat_present) %>% distinct() %>% 
  group_by(group) %>% 
  summarise(n.species = n(), marine = sum(biome_marine), freshwater = sum(biome_freshwater), terrestrial = sum(biome_terrestrial))

## How many species have *un-mapped* inland wetland habitats and *no other* inland habitats
T1 = sp.data %>% filter(!TaxonID %in% as.data.frame(sp.data %>% filter(Habitat_present %in% inland_mapped))$TaxonID) %>% 
  filter(TaxonID %in% as.data.frame(sp.data %>% filter(Habitat_present %in% habs_unmappedWetland))$TaxonID) %>% 
  pivot_longer(c(biome_terrestrial, biome_freshwater), names_to = "realm", values_to = "presence") %>%
  select(!Habitat_present) %>% distinct() %>% 
  group_by(realm) %>% summarise(n.species_unmappedWetlandHabs = sum(presence))
  

## compare number of species coded to inland system but with no inland habitats + those with only unmapped habitats
T1 = sp.data %>% filter(!TaxonID %in% as.data.frame(sp.data %>% filter(Habitat_present %in% inland_mapped))$TaxonID) %>% 
    pivot_longer(c(biome_terrestrial, biome_freshwater), names_to = "realm", values_to = "presence") %>%
  select(!Habitat_present) %>% distinct() %>% 
  group_by(realm) %>% summarise(n.species_NoMappedInlandHabs = sum(presence)) %>% 
  left_join(T1) %>% mutate(sp.NoInlandHabitats = n.species_NoMappedInlandHabs - n.species_unmappedWetlandHabs)
write.csv(T1, "Tables/Summary_N.SpeciesInlandSystem.NoInlandHabitats.csv", row.names = F)

T2 = sp.data %>% filter(!TaxonID %in% as.data.frame(sp.data %>% filter(Habitat_present %in% inland_mapped))$TaxonID) %>% ## not species that have at least one inland mapped habitat
  filter(!TaxonID %in% as.data.frame(sp.data %>% filter(Habitat_present %in% habs_unmappedWetland))$TaxonID) %>%  ## not species that have at least one unmapped inland wetland habitat
  filter(biome_freshwater == TRUE | biome_terrestrial == TRUE) %>% distinct()
write.csv(T2, "Tables/SpeciesDetails_N.SpeciesInlandSystem.NoInlandHabitats.csv", row.names = F)

T3 = T2 %>% count(Habitat_present, group) %>% 
  pivot_wider(names_from = Habitat_present, values_from = n)
write.csv(T3, "Tables/SummaryHabitatGroup_N.SpeciesInlandSystem.NoInlandHabitats.csv", row.names = F, na = "")

## The question is: for these species, is it better to map all their inland range as suitable habitat or no inland AOH at all

## Are there any species *exclusively* associated with inland that do not have mapped or unmapped inland habitats
nrow(sp.data %>% filter(!TaxonID %in% as.data.frame(sp.data %>% filter(Habitat_present %in% inland_mapped))$TaxonID) %>% ## not species that have at least one inland mapped habitat
  filter(!TaxonID %in% as.data.frame(sp.data %>% filter(Habitat_present %in% habs_unmappedWetland))$TaxonID) %>%  ## not species that have at least one unmapped inland wetland habitat
  filter(biome_freshwater == TRUE | biome_terrestrial == TRUE) %>% distinct() %>% 
  filter(biome_marine == FALSE))


## 3. How many species are coded as occurring in the marine system but have no marine mapped habitats
Xwalk_marine <- Xwalk %>% filter(Pipeline == "marine")
marine_mapped <- unique(Xwalk_marine$code)

T1 = sp.data %>% filter(!TaxonID %in% as.data.frame(sp.data %>% filter(Habitat_present %in% marine_mapped))$TaxonID) %>% 
  filter(biome_marine == TRUE) %>% 
  select(!Habitat_present)  %>% distinct() %>% 
  group_by(group) %>% summarise(n.species = n())
write.csv(T1, "Tables/Summary_N.SpeciesMarineSystem.NoMarineHabitats.csv", row.names = F)

T2 = sp.data %>% filter(!TaxonID %in% as.data.frame(sp.data %>% filter(Habitat_present %in% marine_mapped))$TaxonID) %>% 
  filter(biome_marine == TRUE) %>% distinct()
write.csv(T2, "Tables/SpeciesDetails_N.SpeciesMarineSystem.NoMarineHabitats.csv", row.names = F)

T3 = T2 %>% count(Habitat_present, group) %>% 
  pivot_wider(names_from = Habitat_present, values_from = n)
write.csv(T3, "Tables/SummaryHabitatGroup_N.SpeciesMarineSystem.NoMarineHabitats.csv", row.names = F, na = "")


## Are there any species *exclusively* associated with marine that do not have mapped or unmapped marine habitats
sp.data %>% filter(!TaxonID %in% as.data.frame(sp.data %>% filter(Habitat_present %in% marine_mapped))$TaxonID) %>% 
  filter(biome_marine == TRUE) %>% distinct() %>% 
  filter(biome_freshwater == FALSE & biome_terrestrial == FALSE)
## 6 species - habitats are all either intertidal supratidal or unknown
## flag 3 of these species are coded to classes that have been moved to the inland approach by if system coding used they will be excluded