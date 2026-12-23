
## updated 24.10.2026
## By: Chess Ridley


############################################ ##
## Data preparation for STAR metric - unified ##
############################################ ##

rm(list=ls())
library(tidyverse)
library(data.table)
library(openxlsx)


############################################## #
## 1. Combine Red List species data ----

## 1.1 Reformat  ## note: both assessment and taxonomy data contain duplicates for some reason
f = list.files("../RawData/IUCNRedList_2025-2/RL_Data", "assessments.csv$", recursive = T, full.names = T)
RLassessment <- rbindlist(lapply(f, read.csv)) %>% distinct()

RLassessment <- RLassessment %>% 
  mutate(biome_terrestrial = str_detect(RLassessment$system, "Terrestrial"),
         biome_freshwater = str_detect(RLassessment$system, "Freshwater"),
         biome_marine = str_detect(RLassessment$system, "Marine")) %>% 
  rename( "p_e" = possiblyExtinct,
          "p_eW" = possiblyExtinctInTheWild) %>% 
  dplyr::select(assessmentId, internalTaxonId, scientificName, redlistCategory, 
                redlistCriteria, populationTrend, biome_terrestrial, biome_freshwater, biome_marine, p_e, p_eW)

f = list.files("../RawData/IUCNRedList_2025-2/RL_Data", "taxonomy.csv$", recursive = T, full.names = T)
RLtax <- rbindlist(lapply(f, read.csv)) %>% distinct() %>%
  select(internalTaxonId, scientificName, kingdomName, phylumName, className, orderName, familyName, genusName, authority) 

allRL <- RLassessment %>% 
  full_join(RLtax) %>% distinct()

rm(list=ls()[!ls() %in% c("allRL")])


## Taxonomic filters
comprehensive <- read.xlsx("../RawData/IUCNRedList_2025-2/ComprehensivelyAssessedGroups_FilteringDetails.xlsx") %>% 
  rename(group = Group)

## A: Mammals, birds, amphibians, reptiles
comprehensive %>% filter(class%in% c("AMPHIBIA", "AVES", "MAMMALIA", "REPTILIA"))
allRL <- allRL %>% mutate(
  group = ifelse(className == "MAMMALIA", "Mammal", 
                 ifelse(className == "AVES", "Bird", 
                        ifelse(className == "AMPHIBIA", "Amphibian",
                               ifelse(className == "REPTILIA", "Reptile", NA))))
)


## B: FW & Marine fishes
comprehensive %>% filter(str_detect(group, "fishes|Shark"))
allRL <- allRL %>% mutate(
  group = ifelse(biome_marine == TRUE & biome_freshwater + biome_terrestrial == 0 & className %in% c("ACTINOPTERYGII", "MYXINI","PETROMYZONTI", "SARCOPTERYGII"),
                 "Marine fish",
                 ifelse(biome_marine == TRUE & biome_freshwater == TRUE & className %in% c("ACTINOPTERYGII", "MYXINI","PETROMYZONTI", "SARCOPTERYGII"),
                        "Marine-Freshwater fish",
                 ifelse(biome_freshwater == TRUE & className %in% c("ACTINOPTERYGII", "MYXINI","PETROMYZONTI", "SARCOPTERYGII"),
                        "Freshwater fish", group))))


## C:Other marine

## Alternative for labelling mangroves and seagrasses -- species in polygons
f = list.files("../RawData/IUCNRedList_2025-2/polygons", "polygonmeta", full.names = T)
f = f[str_detect(f, "SEAGRASSES|MANGROVES")]
MPlant = rbindlist(lapply(f, read.csv))

Coral_families = comprehensive[comprehensive$group == "Reef-forming corals" & is.na(comprehensive$genus),]$family
Coral_genus = comprehensive[comprehensive$group == "Reef-forming corals" & is.na(comprehensive$family),]$genus
Lobster_families = as.data.frame(comprehensive %>% filter(system == "Marine" & order == "DECAPODA"))$family

allRL <- allRL %>% mutate(
  group = ifelse(className == "CHONDRICHTHYES","Sharks, Rays & Chimaeras",
                 ifelse(className == "MEROSTOMATA", "Horseshoe crabs", 
                        #ifelse(familyName %in% MPlant_families, "Mangroves and seagrasses", ## if filtering by list of families - changed 
                         ifelse(internalTaxonId %in% MPlant$id_no, "Mangroves and seagrasses",
                                      ifelse(familyName %in% Coral_families, "Reef-forming corals",
                                             ifelse(genusName %in% Coral_genus, "Reef-forming corals", 
                                                    ifelse(familyName %in% Lobster_families, "Lobster", 
                                                           ifelse(className == "CEPHALOPODA","Cephalopod",group))))))))
  #)
## note cephalopods are comprehensively assessed but 8 NT or TH compared to 422 DD & 324 LC

## D: Rest of freshwater
allRL <- allRL %>% mutate(group = ifelse(orderName == "ODONATA", "Odonate",
           ifelse(familyName %in% c("ALPHEIDAE",
                                     "ASTACIDAE", "ATYIDAE", "CAMBARIDAE",
                                     "DESMOCARIDIDAE", "EURYRHYNCHIDAE",
                                     "GECARCINUCIDAE", "PALAEMONIDAE",
                                     "PARASTACIDAE", "POTAMIDAE", "POTAMONAUTIDAE",
                                     "PSEUDOTHELPHUSIDAE", "TRICHODACTYLIDAE",
                                     "TYPHLOCARIDIDAE"), "Freshwater crabs, crayfish and shrimp", group))                        
)

summary(as.factor(allRL$group))

write.csv(allRL, "WorkingData/2025-2_TaxonomicFiltering_allRL.csv", row.names = F) ## This is used as the starting point for the full species list and inclusion/exclusion record


allRL <- allRL %>% filter(!is.na(group))
sp_included <- as.data.frame(allRL %>% count(className, orderName, familyName))
length(unique(allRL$scientificName)) 


rm(list=ls()[!ls() %in% c("allRL")]) ## cleanup environment

## 1.2 filter for relevant threat status etc.. 
allRL <- allRL %>% 
  mutate(code = recode(redlistCategory,
                       "Critically Endangered" = "CR",
                       "Endangered" = "EN",
                       "Vulnerable" = "VU",
                       "Near Threatened" = "NT")) %>% 
  filter(code %in% c("CR", "EN", "VU", "NT"))

allRL %>% group_by(group) %>% count()

summary(as.factor(allRL$code))
summary(as.factor(allRL$p_e))
summary(as.factor(allRL$p_eW))


## Check how many p_Ex and p_EXW - do once and keep these in  ----
nrow(allRL %>% filter(p_eW == "true" |p_e == "true")) ## would remove 480 species

## Check realms
summary(as.factor(allRL$biome_marine))
summary(as.factor(allRL$biome_freshwater))
summary(as.factor(allRL$biome_terrestrial))



## Red List codes ----
redlistcodes <- data.frame(redlistCategory=c("Near Threatened","Vulnerable","Endangered","Critically Endangered"),
                           RLStatus=c("NT","VU","EN","CR"), RLcode=as.integer(c(1,2,3,4)))
## Add in codes
allRL <- left_join(allRL %>% select(!code), redlistcodes)
summary(allRL)



write.csv(allRL, "WorkingData/2025-2_Unified_species_baseData.csv", row.names = F)




################################## #
rm(list=ls()[!ls() %in% c("allRL", "DIR", "DIR2")])
## 2. Reformat Threats data from Raw export ----
allRL <- read.csv("WorkingData/2025-2_Unified_species_baseData.csv") 

# 2.2 Remove threats outside scope ----
## Timing: past, unlikely to return threats
# (1=past, unlikely to return threats, 2=ongoing, 5=past likely to return, 3=future, 4=unknown)
f = list.files("../RawData/IUCNRedList_2025-2/RL_Data", "threats.csv$", recursive = T, full.names = T)
allthreats <- rbindlist(lapply(f, read.csv))[,-1] %>% filter(internalTaxonId %in% allRL$internalTaxonId)

allthreats$timing[allthreats$timing == ""] <- "Unknown"

allthreats <- allthreats %>% 
  dplyr::select(!c("stressCode", "stressName", "ancestry", "internationalTrade", "text")) %>% 
  rename(REF = code,
         DESCRIPTION = name) %>% 
  mutate(CodeLevel1 = str_extract(REF, "^[0-9]{1}"),
         timing = recode(timing,
                         "Past, Unlikely to Return" = 1,
                         "Ongoing" = 2,
                         "Future" = 3,
                         "Unknown" = 4,
                         "Past, Likely to Return" = 5)) %>% 
  full_join(allRL, by = c("assessmentId" = "assessmentId",
                          "internalTaxonId" = "internalTaxonId",
                          "scientificName" = "scientificName")) %>% 
  left_join(read.csv("../RawData/ThreatCodes.csv")[,-1],
            by = "REF")

## Check there's only one assessment per species
dim(unique(allthreats[,c("scientificName","assessmentId")])) ## should be the same as allRL

## Change names
allthreats <- allthreats %>%
  rename(TaxonID=internalTaxonId, code=REF)
summary(allthreats)
unique(allthreats$code)

## Remove species with no threats ----
allthreats <- allthreats %>% filter(!is.na(code))
length(unique(allthreats$scientificName)) 


## ** Count species per group with threats data ----
allthreats %>%  group_by(group) %>% count(scientificName) %>% count() %>% rename("n.withThreats" = n) %>% 
  left_join(allRL %>% group_by(group) %>% count() %>% rename("n.allRL" = n)) %>% 
  mutate(proportion = n.withThreats/n.allRL)


## Remove past, unlikely to return threats (1=past, unlikely to return threats, 2=ongoing, 5=past likely to return, 3=future, 4=unknown)
summary(as.factor(allthreats$timing))
allthreats <- allthreats[!allthreats$timing==1,] 
length(unique(allthreats$scientificName))  



## SS key % population decline ----
## Scope (1=whole, 4=unknown)

## Change NAs in scope and severity to medians 
summary(as.factor(allthreats$scope))
summary(as.factor(allthreats$severity))

allthreats$scope[allthreats$scope == ""] <- "Missing"
allthreats$severity[allthreats$severity == ""] <- "Missing"

## Severity (1=very rapid declines, 2=Rapid Declines, 3=Slow, Significant Declines, 4=Causing/Could cause fluctuations, 5=negligible declines, 6=no decline, 7=Unknown)
scopecode <- data.frame(scopename=c("Whole (>90%)","Majority (50-90%)","Minority (<50%)","Unknown", "Missing"),
                        scope=c(1,2,3,4, 4), ScopeC=c(3,2,1,2, 2)) 
scopecode
severitycode <- data.frame(severityname=c("Very Rapid Declines","Rapid Declines","Slow, Significant Declines",
                                          "Negligible declines","No decline","Causing/Could cause fluctuations","Unknown", "Missing"),
                           severity=c(1,2,3,5,6,4,7, 7),
                           SeverityC=c(5,4,3,2,1,3,3, 3))
severitycode

## Add in codes
allthreats <- allthreats %>%
  rename(scopename = scope,
         severityname = severity)
scopecode$scope <- as.factor(scopecode$scope)
severitycode$severity <- as.factor(severitycode$severity)
allthreats <- left_join(allthreats, scopecode)
allthreats <- left_join(allthreats, severitycode)



######################################## #
## 2.3. Thematic threat codes ----

## Add level 1 & 2 threats code --
allthreats <- allthreats %>% 
  mutate(CodeLevel1 = str_extract(code, "^[0-9]+"),
         CodeLevel2 = str_extract(code, "^[0-9]+.[0-9]+"))



################################### ##
## 2.4. Calculate and add SS  ----

## SS % population decline
SScode <- data.frame(ScopeC=rep(c(3,2,1), each=6),
                     SeverityC=rep(c(5,4,3,2,1,3), times=3),
                     SS=c(63,24,10,1,0,10,52,18,9,0,0,9,24,7,5,0,0,5) )
SScode


## Add in SScode and remove SS=0 
## join
allthreats <- left_join(allthreats, SScode, by = c("ScopeC" = "ScopeC", "SeverityC" = "SeverityC"), relationship = "many-to-many")
allthreats <- unique(allthreats)
summary(allthreats$SS)


## Remove SS==0
length(which(allthreats$SS==0)) # 3686 threat-species combinations
neg_threats <- allthreats[which(allthreats$SS==0),]
length(unique(neg_threats$scientificName)) #1623 species
allthreats <- allthreats[-which(allthreats$SS==0),]
length(unique(allthreats$scientificName)) #22817 species
summary(allthreats)


write.csv(allthreats, "WorkingData/2025-2_unified_threatsData.csv")



## check which threats (finest level) occur more than once for a single species
n.duplicateThreats = allthreats %>% group_by(code,scientificName) %>% count() %>% filter(n>1) %>% arrange(desc(n))
n.duplicateThreats %>% ungroup() %>% count(code) ## overwhelmingly 8.1.2 - some 8.2.2 and 8.4.2


## Table of the number of species-threats either missing or unknown - grouped by threat within TaxGroup
t1 = allthreats %>% filter(scopename== "Unknown"|scopename == "Missing"|severityname == "Unknown"|severityname == "Missing") %>% 
  group_by(group,CodeLevel2) %>% count() %>% rename(n.SpThr_MissUnk = n) %>% 
  left_join(allthreats %>% group_by(CodeLevel2) %>% count(scientificName)  %>% count() %>% 
              rename(TotalSpecies = n), by = "CodeLevel2") %>% 
  left_join(allthreats %>% group_by(group) %>% count(scientificName) %>% count() %>% 
              rename(TotalSpecies_group = n), by = "group") %>% 
  left_join(allthreats %>% group_by(CodeLevel2) %>% count() %>% 
              rename(TotalSpecies_threats = n), by = "CodeLevel2")%>% 
  left_join(allthreats %>% group_by(CodeLevel2, group) %>% count() %>%
              rename(TotalSpeciesThreats_groupCode = n)) %>% 
  mutate(group = paste0(group, "\n (", TotalSpecies_group, " species)"),
         X.SpThr_MissUnk = paste0(n.SpThr_MissUnk, " (", round(100*n.SpThr_MissUnk/TotalSpeciesThreats_groupCode, 0), "%)")) %>% 
  select(!c(TotalSpecies_group, TotalSpeciesThreats_groupCode, n.SpThr_MissUnk)) %>% 
  pivot_wider(names_from = group, values_from = X.SpThr_MissUnk)
write.csv(t1, "Tables/Table_MissingORUnknownSS_PerL2ThreatandGroup.csv", row.names = F)


## 3. Remove species without range maps ----

allthreats <- read.csv("WorkingData/2025-2_unified_threatsData.csv")[,-1]
length(unique(allthreats$scientificName)) #22,817

## Extract meta-data from polygon data - RUN ONCE ----
library(sf)

## birds
  f = list.files("../RawData/IUCNRedList_2025-2/polygons", ".gpkg$", full.names = T)
  poly.tmp <- sf::st_read(f)
  poly.tmp$geomtype = as.character(sf::st_geometry_type(poly.tmp))
  write.csv(as.data.frame(poly.tmp) %>% select(!geom),
            paste0("../RawData/IUCNRedList_2025-2/polygons/", str_extract(f, "[A-Z0-9_]+(?=.gpkg$)"), "_polygonmeta.csv"))



## 4.3 Read all polygon meta-data back in and filter
  rm(list=ls()[!ls() %in% c("allthreats")])

## If other groups included ## **
# f = list.files("../RawData/IUCNRedList_2025-2/polygons", "polygonmeta", full.names = T)
# f = f[!str_detect(f, "BOTW")]
# f
# 
# my_read <- function(x=f[4]){
#   tmp = read.csv(x)
#   if(str_detect(x, "CEPHALOPOD")){
#     colnames(tmp) <- tolower(colnames(tmp))
#     tmp <- tmp %>% mutate(generalisd = NA)
#   } else if(names(tmp[26]) == "terrestria"){
#    tmp = tmp %>% rename(terrestrial = terrestria)
#   } else if(names(tmp[26]) == "terrestial"){
#     tmp = tmp %>% rename(terrestrial = terrestial)
#   }
#   tmp = tmp %>% select(id_no, sci_name, presence, origin, seasonal, generalisd)
#   return(tmp)
# }
# poly.meta <- rbindlist(lapply(f, my_read))
# names(poly.meta)

## Add birds - after restricting to polygons and multi-polygons
f = list.files("../RawData/IUCNRedList_2025-2/polygons", "BOTW_2025_polygonmeta.csv", full.names = T)
f
birds = read.csv(f) 

## If other groups to add to ## **
# poly.meta <- rbind(poly.meta  %>% 
#                      rename(scientificName = sci_name),
#                    birds %>%
#                      select(sisid, sci_name, presence, origin, seasonal, generalisd) %>%
#                      rename(id_no = sisid,
#                             scientificName = sci_name))

## For bird sample
poly.meta <- birds %>%
  select(sisid, sci_name, presence, origin, seasonal, generalisd) %>%
  rename(id_no = sisid,
         scientificName = sci_name)

length(unique(poly.meta$scientificName))
rm(birds)


## restrict to relevant ranges
species = unique(allthreats$scientificName)
species_pEX <- unique(as.data.frame(allthreats[allthreats$p_e == "true" | allthreats$p_eW == "true",])$scientificName)

### Include possibly extinct parts of the range for species that are possibly extinct
if(length(species_pEX) > 0){
  poly.metapEX <- poly.meta[poly.meta$scientificName %in% species_pEX,] %>%
    filter(presence == 1 | presence == 2 | presence == 4) %>%
    filter(origin == 1 | origin == 2 | origin == 6)
} else {
  species_pEX = c()
  poly.metapEX <- data.frame()}
### Only extant and probably extant parts of the range for all other species 
poly.meta <- poly.meta[poly.meta$scientificName %in% c(species[!species %in% species_pEX]),] %>%
  filter(presence == 1 | presence == 2) %>%
  filter(origin == 1 | origin == 2 | origin == 6)

if(nrow(poly.metapEX) > 0){
  poly.meta = rbind(poly.meta, poly.metapEX)
}
rm(poly.metapEX, species_pEX)

# Remove species with generalised range maps
summary(as.factor(poly.meta$generalisd))

poly.meta$generalisd[is.na(poly.meta$generalisd)] <- 0 ## assume if missing, range is not generalised

## investigate species with generalised ranges
range_gen <- poly.meta %>% filter(generalisd == 1) 
sp_rangegen <- allthreats %>% filter(scientificName %in% range_gen$scientificName) %>% 
  distinct(scientificName, group)
summary(as.factor(sp_rangegen$group))


poly.meta <- poly.meta %>% filter(generalisd == 0) ## retain only un-generalised



## Number of species with range maps 
nrow(allthreats %>% filter(TaxonID %in% poly.meta$id_no)) 


allthreats <- allthreats %>% filter(TaxonID %in% poly.meta$id_no)
length(unique(allthreats$scientificName)) 


## 4. Non-spatial STAR calculation per species per threat ----
## 4.1 FUNCTION ----
## speciesareas only needs to be specified if t.only = FALSE
STARfunGLOBAL <- function(threatsdata, speciesareas, t.only = FALSE){
  
  if(t.only == FALSE){
    # Add prop restorable 
    threatsdata <- inner_join(threatsdata, unique(speciesareas[,c("scientificName","propRestorableAOH","RLstatus","RLcode"),]))
    threatsdata <- unique(threatsdata)
  }
  
  # Relative contribution of threat
  threatsdata <- threatsdata %>%
    group_by(scientificName) %>%
    mutate(SpeciesTotalSS=sum(SS)) %>%
    ungroup() %>%
    mutate(propSS=SS/SpeciesTotalSS)
  
  # Some threats will produce NaNs because 0/0, change these to 0 
  #if(length(which(is.na(threatsdata$propSS)))>0) threatsdata$propSS[which(is.na(threatsdata$propSS))] <- 0
  
  ## STAR score
  threatsdata$STAR <- threatsdata$propSS * threatsdata$RLcode * 100 
  
  if(t.only == FALSE){
    ## Restoration score
    threatsdata$Rscore <- threatsdata$propSS * threatsdata$RLcode * 100 * threatsdata$propRestorableAOH * 0.29
    ## Sum by species
    spstar <- threatsdata %>%
      group_by(scientificName, CodeLevel2) %>%
      summarise(STAR=sum(STAR), Rscore=sum(Rscore))
    spstar <- spstar %>%
      left_join(speciesareas[,c("scientificName","Group","RLstatus","propRestorableAOH")]) %>%
      distinct()
  } else {
    ## Sum by species
    spstar <- threatsdata
  }
  
  ## Sum by threat level for presentation 
  threatsdata$CodePresent <- threatsdata$CodeLevel1
  threatsdata$CodePresent[which(threatsdata$CodeLevel1==2)] <- threatsdata$CodeLevel2[which(threatsdata$CodeLevel1==2)] 
  threatsdata$CodePresent[which(threatsdata$CodeLevel1==5)] <- threatsdata$CodeLevel2[which(threatsdata$CodeLevel1==5)] 
  
  if(t.only == FALSE){
    l1star <- threatsdata %>%
      group_by(CodePresent) %>%
      summarise(STAR=sum(STAR), Rscore=sum(Rscore))
    ## Sum by Level 2 threat
    l2star <- threatsdata %>%
      group_by(CodeLevel2) %>%
      summarise(STAR=sum(STAR), Rscore=sum(Rscore))
  } else {
    l1star <- threatsdata %>%
      group_by(CodePresent) %>%
      summarise(STAR=sum(STAR))
    ## Sum by Level 2 threat
    l2star <- threatsdata %>%
      group_by(CodeLevel2) %>%
      summarise(STAR=sum(STAR))
  }
  
  output <- list(level1star=l1star, level2star=l2star, speciesstar=spstar)
  return(output)
  
}

## RUN ----
## 4.2 Global  ----

globalSTAR <- STARfunGLOBAL(allthreats, t.only = TRUE)
names(globalSTAR)

## 4.3 EXPORT

summary(globalSTAR[[3]])
globalSTAR[[3]][1:10,]
write.csv(globalSTAR[[3]], "output_STAR/STAR_UnifiedRLv2025-2_Global_speciesthreat.csv")

STAR = globalSTAR[[3]]
sum(STAR$STAR)
length(unique(STAR$scientificName)) # 45





