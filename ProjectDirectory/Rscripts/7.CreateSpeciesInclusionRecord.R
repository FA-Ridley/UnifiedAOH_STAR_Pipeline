## Create species data filtering records

## Stages: 
### Red List download (assessment and threats)
### Base Data (i.e taxonomic filtering)
### Threats data (i.e at least one relevant threat)
### STAR scores (with relevant range map)
### Unified AOH meta (fit criteria for either inclusion of inland or marine AOH)
###         Some relevant AOH mapped (i.e range intersects realm if to be included)

#library(sf)
library(tidyverse)
library(data.table)

## Raw Red List data - baseline species list 
splist = read.csv("WorkingData/2025-2_TaxonomicFiltering_allRL.csv") %>% 
  select(assessmentId, internalTaxonId,scientificName,className,orderName, familyName,group) %>% 
  mutate(RLRawAssessments = 1,
         group = ifelse(is.na(group), "Xcluded groups (not comprehensively assessed)", group))

## check the sparse matrix for reptiles - for checking errors
# library(Matrix)
# l.SparseMs_species <- list.files("output_unifiedSTAR/STAR1km/ByTaxGroup/Unified/sparseMs", full.names = T)
# load(l.SparseMs_species[19])
# sp = colnames(m.STAR)

## FUNCTIONS for clean loading
my_st_read = function(x){
  tmp = read.csv(x)
  names(tmp) <-tolower(names(tmp))
  if(c("id_no") %in% names(tmp)){
    tmp = tmp %>% 
      rename(internalTaxonId = id_no)
  } else if(c("sisid") %in% names(tmp)){
    tmp = tmp %>% 
      rename(internalTaxonId = sisid)
  }
  return(tmp %>% select(internalTaxonId))
}


## AOH prevalence data
## marine
l.mp_marine <- list.files("output_AOH/UnifiedAOH_Marine/map_prevalence", full.names = T, recursive = T)
l.mp_marine <- l.mp_marine[!str_detect(l.mp_marine, "test")] ## either restrict to to or exclude test batch
mp_marine <- rbindlist(lapply(l.mp_marine, read.csv))
## inland
l.mp_inland <- list.files("output_AOH/UnifiedAOH_Inland/map_prevalence", full.names = T, recursive = T)
l.mp_inland <- l.mp_inland[!str_detect(l.mp_inland, "test")] ## either restrict to to or exclude test batch
mp_inland <- rbindlist(lapply(l.mp_inland, read.csv))
## Unified
f = list.files("output_AOH/UnifiedAOH", "UnifiedMapPrevalence_", full.names = T, recursive = T)
f = f[!str_detect(f, "test.csv")]
mp_unified <- rbindlist(lapply(f, read.csv))

## Other datasets
l.data = list(RLRawthreats = rbindlist(lapply(list.files("../RawData/IUCNRedList_2025-2/RL_Data",
                                                         "threats.csv$", recursive = T, full.names = T), 
                                              read.csv)) %>% select(internalTaxonId),
              RLRawrangePolygons = rbindlist(lapply(list.files("../RawData/IUCNRedList_2025-2/polygons", "polygonmeta", full.names = T, recursive = T),
                                               my_st_read)),
              baseData = read.csv("WorkingData/2025-2_Unified_species_baseData.csv") %>% select(internalTaxonId),
              threatData = read.csv("WorkingData/2025-2_unified_threatsData.csv")[,-1] %>% 
                rename(internalTaxonId = TaxonID) %>% select(internalTaxonId),
              AOHGenerated_eitherTrack = read.csv("output_AOH/UnifiedAOH/mp_withUnifiedCriteria.csv") %>% 
                rename(internalTaxonId = TaxonID) %>% select(internalTaxonId),
              MeetUnifiedCriteria = read.csv("output_AOH/UnifiedAOH/mp_withUnifiedCriteria.csv") %>% 
                filter(include_marine | include_inland)  %>% 
                         rename(internalTaxonId = TaxonID) %>% select(internalTaxonId),
              RangeInRelevantRealm = rbind(read.csv("output_AOH/UnifiedAOH/mp_withUnifiedCriteria.csv") %>% 
                filter(include_inland & inland_range_all > 0),
                read.csv("output_AOH/UnifiedAOH/mp_withUnifiedCriteria.csv") %>% 
                  filter(include_marine & marine_range_all > 0)) %>% distinct() %>% 
                rename(internalTaxonId = TaxonID) %>% select(internalTaxonId),
              UnifiedAOH_generated = mp_unified %>% 
                rename(internalTaxonId = TaxonID) %>% select(internalTaxonId),
              SomeUnifiedAOH = mp_unified %>% 
                filter(UnifiedAOH > 0) %>% 
                rename(internalTaxonId = TaxonID) %>% select(internalTaxonId),
              FinalSTAR = read.csv("output_STAR/STAR1km/ByTaxGroup/Unified/species_meta.csv")%>% 
                rename(internalTaxonId = TaxonID) %>% select(internalTaxonId)
                )

## For each dataset in l.data create a column with 1 is taxonID present and 0 is absent
for(i in 1:length(l.data)){
  splist = cbind(splist,
                 as.numeric(splist$internalTaxonId %in% l.data[[i]]$internalTaxonId))
  colnames(splist)[ncol(splist)] <- names(l.data)[i]
}

length(unique(splist$internalTaxonId))
splist %>% summarise_at(vars(RLRawAssessments:FinalSTAR), sum, na.rm = T)

t_summaryByGroup = splist %>% group_by(group) %>% 
  summarise_at(vars(RLRawAssessments:FinalSTAR), sum, na.rm = T)

write.csv(splist, "WorkingData/2025-2_TaxonomicFiltering_allRLtoSTAR.csv", row.names = F)
write.csv(t_summaryByGroup, "Tables/SpeciesFilteringSummary_ByGroup.csv", row.names = F)


