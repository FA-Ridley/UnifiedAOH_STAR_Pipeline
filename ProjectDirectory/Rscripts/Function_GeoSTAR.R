

## FUNCTION to calculate STAR per cell

## Loads in an AOH map, calculates relative contribution of each location (cell), and multiples by global STAR
## input = either raster AOH map or sparse matrix & meta-data with fields 'STAR', 'AOH_filepath', 'totalAOH', 'TaxonID', 'assessmentId', 'scientificName'
## output = sparse matrix with single column of fractional cover AOH

CalculateSTAR_perCell <- function(rownumber = 1, scores = d.STAR, input_filetype = ".tif", 
                             #r = r.template, ## only used to crop raster which is now done in Unify AOH
                             out = "m.STAR"){ ## options for out = c("m.XAOH", "m.STAR")
  if(input_filetype == ".RData"){
    load(scores$AOH_filepath[rownumber])
    if(sum(str_detect(ls(), "m.AOH")) >0){
      matrix <- m.AOH
      rm(m.AOH)
    }
    m.XAOH <- Matrix(matrix(matrix[,"AOH"],
                            ncol= 1), sparse = TRUE)
    
  } else if(input_filetype == ".tif"){
    r.AOH = rast(scores$AOH_filepath[rownumber])
    #r.AOH <- terra::crop(r.AOH, r, extend = T, mask = T) ## needed if AOH maps are stored in trimmed form
    SumAOH = as.numeric(scores$totalAOH[rownumber]) ## ** Get total global AOH from table
    
    if(out == "m.XAOH"){
      r.AOH = terra::classify(r.AOH,
                              matrix(c(NA,0),
                                     ncol= 2,byrow = T))
      m.XAOH <- as(matrix(values(r.AOH, mat = FALSE), ncol= 1), "CsparseMatrix")
      colnames(m.XAOH) <- paste(scores$TaxonID[rownumber],
                                scores$assessmentId[rownumber],
                                scores$scientificName[rownumber], 
                                sep = "_")
      return(m.XAOH)
    } else if(out == "m.STAR") {
      r.STAR = (r.AOH/SumAOH) * scores$STAR[rownumber] ## Apply STAR calculation
      r.STAR = terra::classify(r.STAR,
                               matrix(c(NA,0),
                                      ncol= 2,byrow = T)) ## needed to fit more species in single matrix - supply layer defining extent separately
      m.STAR <- as(matrix(values(r.STAR, mat = FALSE), ncol= 1), "CsparseMatrix")
      
      colnames(m.STAR) <- paste(scores$TaxonID[rownumber],
                                scores$assessmentId[rownumber],
                                scores$scientificName[rownumber], 
                                sep = "_")
      return(m.STAR)
    }
  }
}