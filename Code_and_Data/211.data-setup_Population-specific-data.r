rm(list=ls())

## Helper: make the script robust to being run via Rscript from any directory
## or sourced interactively. We want relative source() calls and ./Model outputs
## to resolve under Code_and_Data/.
Get.Script.Dir <- function() {
  cmdArgs <- commandArgs(trailingOnly = FALSE)
  fileArg <- cmdArgs[grep("^--file=", cmdArgs)]
  if (length(fileArg) > 0) {
    return(normalizePath(dirname(sub("^--file=", "", fileArg[1]))))
  }
  ## When sourced() interactively, sys.frame(1)$ofile is usually available.
  return(tryCatch(normalizePath(dirname(sys.frame(1)$ofile)), error = function(e) getwd()))
}

SCRIPT_DIR <- Get.Script.Dir()
if (!identical(getwd(), SCRIPT_DIR)) {
  setwd(SCRIPT_DIR)
}

args <- commandArgs(TRUE)

# This script is normally run via: Rscript 211.data-setup_Population-specific-data.r DATATAG IndexTag dataPath FFlag
# When running interactively via source(), commandArgs(TRUE) is often empty. In that case,
# set DATATAG/IndexTag/dataPath/FFlag in your session BEFORE sourcing this script.
if (length(args) >= 4) {
  DATATAG <- args[1] # e.g. "ChineseData_Global_TotalGM"
  IndexTag <- args[2] # e.g. "TotalGM"
  dataPath <- args[3]
  FFlag <- args[4]
} else {
  # Interactive fallback: use existing variables if they exist, otherwise use defaults below.
  # You can override these defaults by defining DATATAG/IndexTag/dataPath/FFlag in your session BEFORE source().

  ## Default parameters for running this script without command-line args.
  ## NOTE: This repo expects scripts to be run from the Code_and_Data/ directory.
  ## For the CCBD example CSV in the repo root, dataPath should point to the parent folder.
  DEFAULTS <- list(
    DATATAG  = "CCBD_bl",
    IndexTag = "Left.CorticospinalTract.FA",
    dataPath = file.path(SCRIPT_DIR, ".."),
    FFlag    = "DTI"
  )

  if (!exists("DATATAG", inherits = TRUE))  DATATAG  <- DEFAULTS$DATATAG
  if (!exists("IndexTag", inherits = TRUE)) IndexTag <- DEFAULTS$IndexTag
  if (!exists("dataPath", inherits = TRUE)) dataPath <- DEFAULTS$dataPath
  if (!exists("FFlag", inherits = TRUE))    FFlag    <- DEFAULTS$FFlag

  warning(
    paste0(
      "Running interactively via source() without 4 command-line args; using defaults where needed:\n",
      "  DATATAG=", DATATAG, "\n",
      "  IndexTag=", IndexTag, "\n",
      "  dataPath=", dataPath, "\n",
      "  FFlag=", FFlag, "\n",
      "To override: set these variables before source(), or run via Rscript with 4 args."
    )
  )
}

DATA.TAG <- DATATAG
Datadir <- paste0(dataPath, "/", DATA.TAG, ".csv")

# Validate FFlag before using in conditions:
if (is.null(FFlag) || length(FFlag) == 0 || is.na(FFlag)) {
  stop("FFlag is missing/NA. Provide it as the 4th argument (e.g., 'Global') or set FFlag before source().")
}



## COMMON LIBRARIES AND FUNCTIONS
source("100.common-variables.r")
source("101.common-functions.r")

source("200.variables.r")

ZZScore <- Infer.ZZScore(IndexTag, FFlag)

## SCRIPT SPECIFIC LIBRARIES

## SCRIPT SPECIFIC FUNCTIONS
Env.Flag <- function(Name, Default=FALSE) {
  Value <- Sys.getenv(Name, unset=NA_character_)
  if( is.na(Value) || Value == "" ) {
    return(Default)
  }
  tolower(Value) %in% c("1","true","t","yes","y","on")
}

Env.Numeric <- function(Name, Default) {
  Value <- Sys.getenv(Name, unset=NA_character_)
  if( is.na(Value) || Value == "" ) {
    return(Default)
  }
  Value <- suppressWarnings(as.numeric(Value))
  if( !is.finite(Value) ) {
    stop(sprintf("Environment variable %s must be numeric.", Name))
  }
  Value
}

Env.List <- function(Name) {
  Value <- Sys.getenv(Name, unset="")
  Value <- trimws(Value)
  if( Value == "" ) {
    return(character(0))
  }
  Items <- trimws(strsplit(Value, ",", fixed=TRUE)[[1]])
  Items[nzchar(Items)]
}

Build.Extra.Fixed.Covariates <- function(RAW.DATA) {
  COVS <- Env.List("EXTRA_FIXED_COVARIATES")
  if( length(COVS) == 0 ) {
    return(list(names=character(0), formula="", params=character(0)))
  }
  MISSING <- setdiff(COVS, names(RAW.DATA))
  if( length(MISSING) > 0 ) {
    stop(sprintf(
      "EXTRA_FIXED_COVARIATES requested missing column(s): %s. Input CSV columns include: %s",
      paste(MISSING, collapse=","),
      paste(names(RAW.DATA), collapse=",")
    ))
  }
  PARAMS <- Env.List("EXTRA_FIXED_COVARIATE_PARAMS")
  if( length(PARAMS) == 0 ) {
    PARAMS <- "mu"
  }
  VALID.PARAMS <- c("mu", "sigma", "nu", "tau")
  BAD <- setdiff(PARAMS, VALID.PARAMS)
  if( length(BAD) > 0 ) {
    stop(sprintf(
      "Unsupported EXTRA_FIXED_COVARIATE_PARAMS value(s): %s. Available: %s",
      paste(BAD, collapse=","),
      paste(VALID.PARAMS, collapse=",")
    ))
  }
  list(
    names=COVS,
    formula=paste0(" + ", paste(COVS, collapse=" + ")),
    params=PARAMS
  )
}

Extra.Fixed.Term <- function(Extra, Param) {
  if( length(Extra$names) == 0 || !Param %in% Extra$params ) {
    return("")
  }
  Extra$formula
}

Build.Study.Random.Set <- function() {
  Mode <- Sys.getenv("STUDY_RANDOM_MODE", unset="mu_and_mu_sigma")
  if( Mode %in% c("mu_and_mu_sigma", "default", "both") ) {
    return(matrix(c(1,0,0,
                    1,1,0),
                  byrow=TRUE,ncol=3,dimnames=list(NULL,c("mu","sigma","nu"))))
  }
  if( Mode %in% c("mu_sigma_only", "mu_sigma", "R110") ) {
    return(matrix(c(1,1,0),
                  byrow=TRUE,ncol=3,dimnames=list(NULL,c("mu","sigma","nu"))))
  }
  stop(sprintf("Unsupported STUDY_RANDOM_MODE: %s. Use mu_and_mu_sigma or mu_sigma_only.", Mode))
}

Filter.FP.Set <- function(FP.SET) {
  FP.MODEL.SET <- Sys.getenv("FP_MODEL_SET", unset="")
  if( FP.MODEL.SET == "" ) {
    return(FP.SET)
  }

  KEEP <- trimws(strsplit(FP.MODEL.SET, ",", fixed=TRUE)[[1]])
  KEEP <- KEEP[nzchar(KEEP)]
  VALID <- apply(FP.SET, 1, paste0, collapse="")
  BAD <- setdiff(KEEP, VALID)
  if( length(BAD) > 0 ) {
    stop(sprintf("Unsupported FP_MODEL_SET value(s): %s. Available: %s.",
                 paste(BAD, collapse=","),
                 paste(VALID, collapse=",")))
  }

  FP.SET[VALID %in% KEEP,,drop=FALSE]
}

Select.Study.Column <- function(RAW.DATA) {
  SOURCE <- Sys.getenv("STUDY_SOURCE", unset="auto")
  SOURCE <- trimws(SOURCE)

  if( SOURCE %in% c("", "auto", "default") ) {
    if( "SITE" %in% names(RAW.DATA) ) {
      return("SITE")
    }
    if( "Dataset" %in% names(RAW.DATA) ) {
      return("Dataset")
    }
    stop("Input CSV must include SITE or Dataset to define internal Study grouping.")
  }

  if( SOURCE %in% names(RAW.DATA) ) {
    return(SOURCE)
  }

  stop(sprintf("STUDY_SOURCE=%s is unavailable. Input CSV columns include: %s",
               SOURCE,
               paste(names(RAW.DATA), collapse=", ")))
}

Apply.Transformed.Sigma.Filter <- function(DATA, Outcome, Sigma=3) {
  Values <- DATA[[Outcome]]
  Finite <- is.finite(Values)

  if( sum(Finite) < 2 ) {
    cat("Transformed 3-sigma filter:", Outcome, "has fewer than 2 finite values; skipped.\n")
    return(DATA)
  }

  Mu <- mean(Values[Finite], na.rm=TRUE)
  Sd <- stats::sd(Values[Finite], na.rm=TRUE)
  if( !is.finite(Sd) || Sd == 0 ) {
    cat("Transformed 3-sigma filter:", Outcome, "has invalid/zero SD; skipped.\n")
    return(DATA)
  }

  Z <- (Values - Mu) / Sd
  Drop <- is.finite(Z) & (abs(Z) > Sigma)
  DATA[[Outcome]][Drop] <- NA

  cat("Transformed 3-sigma filter:", Outcome,
      "sigma=", Sigma,
      "mean=", signif(Mu, 6),
      "sd=", signif(Sd, 6),
      "set_NA=", sum(Drop, na.rm=TRUE),
      "\n")

  DATA
}

## SCRIPT CODE
##
##
for( TESTING in c(1) ) {
  Print.Disclaimer( )
  
  ##
  ## Load and clean real data
  ## (note, most cleaning done by RB in other prior to running this script)
  ##
  
  RAW.DATA <- read.csv(Datadir,stringsAsFactors = TRUE)
  EXTRA.FIXED <- Build.Extra.Fixed.Covariates(RAW.DATA)
  
  ## ------------------------------------------------------------
  ## CCBD column mapping (to match pipeline expected names)
  ## ------------------------------------------------------------
  if( !("SubID" %in% names(RAW.DATA)) && ("eid" %in% names(RAW.DATA)) ) {
    RAW.DATA$SubID <- RAW.DATA$eid
  }
  if( !("SiteID" %in% names(RAW.DATA)) && ("SITE" %in% names(RAW.DATA)) ) {
    RAW.DATA$SiteID <- RAW.DATA$SITE
  }
  ## Study is the internal grouping identifier used for random(Study).
  ## Defaults to SITE when present, otherwise Dataset; override with STUDY_SOURCE.
  STUDY.COLUMN <- Select.Study.Column(RAW.DATA)
  RAW.DATA$Study <- as.factor(RAW.DATA[[STUDY.COLUMN]])
  cat("Study random-effect source column:", STUDY.COLUMN, "\n")
  if( !("dx" %in% names(RAW.DATA)) && ("Diagnosis" %in% names(RAW.DATA)) ) {
    RAW.DATA$dx <- RAW.DATA$Diagnosis
  }
  if( !("Group" %in% names(RAW.DATA)) && ("Diagnosis" %in% names(RAW.DATA)) ) {
    RAW.DATA$Group <- RAW.DATA$Diagnosis
  }
  
  ## Baseline-only filtering: CCBD uses Time==0 to indicate baseline scans
  if( "Time" %in% names(RAW.DATA) ) {
    RAW.DATA <- RAW.DATA[ RAW.DATA$Time==0, ]
  } else if( "RunID" %in% names(RAW.DATA) ) {
    RAW.DATA <- RAW.DATA[ RAW.DATA$RunID=="FirstRun", ]
  }
  ## Ensure RunID exists for downstream bookkeeping columns
  if( !("RunID" %in% names(RAW.DATA)) ) {
    RAW.DATA$RunID <- "FirstRun"
  }
  

  RAW.DATA$Sex <- ifelse(RAW.DATA$Sex == 0, "Female",
                     ifelse(RAW.DATA$Sex == 1, "Male", RAW.DATA$Sex))
  

  
  ##
  ## Perform any transformations necessary for fitting
  ## 
  ## NOTE: for fp()/bfp() functions, Cov$X must be POSITIVE (apply a shift) and SMALL (apply a scaling factor)
  ##
  TRANSFORMATIONS <- list()
  TRANSFORMATIONS[[ "X" ]] <- list("OriginalName"="Age",
                                   "TransformedName"="AgeTransformed",
                                   "toTransformed"=function(Z) { log(Z) }, ## must manually scale X-variable for numerical stability within bfpNA()
                                   "toOriginal"=function(Z) { exp(Z) }
  )
  RAW.DATA[,TRANSFORMATIONS[["X"]][["TransformedName"]]] <- TRANSFORMATIONS[["X"]][["toTransformed"]]( RAW.DATA[, TRANSFORMATIONS[["X"]][["OriginalName"]] ] )
  
  ## NOTE: define these inside local() so the scale factor is captured in the function environment.
  ## Otherwise, saving/loading (RDS) will fail later if ZZScore is not defined in the new session.
  TRANSFORMATIONS[[ "Y" ]] <- local({
    zz <- ZZScore
    list("OriginalName"="OUTCOME", ## We will update these in a moment
         "TransformedName"="OUTCOMETransformed",
         "Scale"=zz,
         "toTransformed"=function(Z) { Z / zz }, ## scale Y for numerical stability
         "toOriginal"=function(Z) { Z * zz }
    )
  })
  
  for( OUTCOME in c(IndexTag) ) {
    RAW.DATA[,sprintf("%sTransformed",OUTCOME)] <- TRANSFORMATIONS[["Y"]][["toTransformed"]]( RAW.DATA[, OUTCOME ] )
  }

  if( Env.Flag("TRANSFORMED_3SIGMA_FILTER", FALSE) ) {
    SIGMA.THRESHOLD <- Env.Numeric("TRANSFORMED_3SIGMA_THRESHOLD", 3)
    for( OUTCOME in c(IndexTag) ) {
      RAW.DATA <- Apply.Transformed.Sigma.Filter(DATA=RAW.DATA,
                                                 Outcome=sprintf("%sTransformed", OUTCOME),
                                                 Sigma=SIGMA.THRESHOLD)
    }
  }
  
  ##
  ## Clean columns and factors
  ## NOTE: Use Additional-element to retain columns not used in the modelling (model columns are Outcomes+Covariates)
  ##
  ## NOTE: dx is expected to exist in the input data (e.g., NC for controls).
  
  COLUMNS <- list(Outcomes=c( paste0(IndexTag, "Transformed") ),
                  Covariates=c("AgeTransformed","Study","Sex",EXTRA.FIXED$names,"dx"),
                  Additional=c("SubID","SiteID","Age","RunID","Group")
  )
  # if( 1 ) {
  #   Sufficiently.Complete.Columns <- names( which( sapply( RAW.DATA, function(X){ sum(!is.na(X))/length(X) } ) > 0.75 ) )
  #   cat("The following columns are 75% complete within RAW.DATA, but not saved within DATA or SUBSET - check:\n")
  #   print(Sufficiently.Complete.Columns[ !Sufficiently.Complete.Columns %in% unique(c(unlist(COLUMNS),sub("Transformed","",COLUMNS$Outcomes))) ])
  #   
  #   cat("We note a columns called 'age', which is almost equal to 'age_days', but contains NAs. For those NAs what is the mean of 'age_days'?\n")
  #   AGG <- aggregate( age_days ~ study, data=droplevels(RAW.DATA[is.na(RAW.DATA$age),]),FUN=function(X){c(mean=mean(X),n=length(X))}, simplify=TRUE )
  #   AGG$age_years <- AGG$age_days[,"mean"]/365.25
  #   print(AGG)
  #   cat("Are we happy with the above list of studies with missing age (but available age_days)?\n")
  # }
  
  
  DATA <- RAW.DATA[,unlist(COLUMNS)] ## only keep selected columns
  rm(RAW.DATA)
  DROP.COLUMNS <- character(0)
  for (OUTCOME in COLUMNS$Outcomes) {
    DROP.COL <- sprintf("%s.DROP", OUTCOME)
    DATA[[DROP.COL]] <- !is.na(DATA[[OUTCOME]]) & (DATA[[OUTCOME]] <= 0)
    DROP.COLUMNS <- c(DROP.COLUMNS, DROP.COL)
  }
  if (length(DROP.COLUMNS) > 0) {
    COLUMNS$Drop <- DROP.COLUMNS
  }
  # DATA$Sex <- ifelse(DATA$Sex == 0, "female",
  #                    ifelse(DATA$Sex == 1, "male", DATA$Sex))
  DATA$sex.original <- DATA$Sex
  DATA$Sex <- factor( as.character(DATA$sex.original), levels=c("Female","Male") )
  warning("Assumptions regarding sex coding")

  is.factor(DATA$dx)
  DATA$dx <- as.factor(DATA$dx)
  DATA$dx <- relevel(DATA$dx,"NC")
  
  
  
  ##
  ## Manually drop specific unused levels
  ##
  DATA <- droplevels(DATA) # make sure there are no left over levels
  
  
  ##
  ## Add INDEX.TYPE column, a script-defined column to separate individuals used to fit the model (ie healthy controls)
  ##
  DATA$INDEX.TYPE   <- factor(DATA$dx=="NC",levels=c(TRUE,FALSE),labels=c("NC","notNC"))
  
  ##
  ## Create unique identifier (INDEX.ID) for each person across all studies
  ## NOTE: This column will be used in later scripts, so it must exist!
  ##
  DATA$INDEX.ID <- factor( paste( DATA$SiteID, DATA$SubID, DATA$Sex, sep="|" ) )
  warning("Created a bespoke INDEX.ID which \"should\" uniquely identify each individual")
  
  
  ##
  ## Check on missing data
  if( 1 ) {
    cat("Proportion of complete values by DATA columns:\n")
    sapply( DATA, function(X){ sum(!is.na(X))/length(X) } )
  }
  
  ##
  ## Reorder dataset
  ## NOTE: This assumes first scan (by age) corresponds to first scan of interest. This may not be true!
  ##
  DATA <- DATA[order(DATA$INDEX.ID,DATA$AgeTransformed),]
  # r <- c(rep(1, 15), rep(5, 5))
  r <- c(rep(1, 15))
  n <- nrow(DATA)
  
  DATA$run <- rep(r, length.out = n)
  DATA$INDICATOR.OB <- (DATA$run==1)
  COLUMNS$Additional <- append( COLUMNS$Additional, "INDICATOR.OB" )
  warning("Within real datasets using ( run==1 ) to select first run within each session")
  
  ##
  ## Create identifer for 'first' scan (INDEX.OB) within each person
  ## NOTE: This column will be used to subset to cross-sectional data, so it must exist!
  ##
  DATA$INDEX.OB <- NA
  DATA$INDEX.OB[ which(DATA$INDICATOR.OB) ] <- Reduce(c,lapply(rle(as.numeric(DATA$INDEX.ID[which(DATA$INDICATOR.OB)]))$lengths,function(k){1:k}))
  warning("Created a bespoke INDEX.OB which \"should\" identify repeat observations of individuals (akin to \"run\" variable)")
  
  
  
  ##
  ## Need to add these new columns to the 'to keep' list
  ##
  COLUMNS$Index <- c("INDEX.ID","INDEX.OB","INDEX.TYPE")
  
  
  
  ##
  ## Attaching some attributes
  ##
  attr(DATA,"columns") <- COLUMNS    
  
  attr(DATA,"tag") <- DATA.TAG
  
  attr(DATA,"Transformations") <- TRANSFORMATIONS
  
  
  ##
  ## Sanity checking dataset 
  ##
  # if( 1 ) {
  #   print( xtabs( ~ addNA(session) + addNA(INDEX.OB), data=DATA ) )
  #   warning("Must ensure session+run Vs INDEX.OB mis-matches are valid (see commented out code to investigate mis-matches)")
  #   
  #   cat("\n\n")
  # }
  # 
  
  ##
  ## Save dataset in RDS format for use in later scripts
  ##
  DATA.PATH <- Build.Data.Cache.Path(DATA.TAG, IndexTag)
  if( !dir.exists( DATA.PATH ) ) {
    dir.create( DATA.PATH, recursive=TRUE )
  }
  
  TOSAVE <- DATA[ , unlist(COLUMNS) ]
  
  attributes(TOSAVE) <- c( attributes(TOSAVE), attributes(DATA)[c("columns","tag","Transformations")] )
  
  Check.Attributes(TOSAVE)
  
  saveRDS(object=TOSAVE,
          file=file.path( DATA.PATH, "DATA.rds"))
  
  
  
  ##
  ## ==============================
  ## Below this point we generate SUBSETs, MODELs, NOVEL datasets derived from DATA
  ##
  
  
  
  for( OUTCOME in COLUMNS$Outcomes) {
    
    
    ## Keep subset folder naming consistent with 3xx scripts under the active OUTPUT_LAYOUT.
    PATHS.LIST <- Create.Folders( Tag=Build.Subset.Tag(DATA.TAG, sub("Transformed$","",OUTCOME)) )
    
    ##
    ## Generate subsets (by outcome[=column] and included/excluded[=rows])
    ## NOTE: excluded implicitly means cross-sectional, ie. only 'first' observation
    ##
    
    WHICH <- list()
    
    WHICH$BASELINE.CONTROL <- with(DATA, (INDEX.TYPE==levels(INDEX.TYPE)[1]) & (INDEX.OB==1))
    warning("Current SUBSET is based on INDEX.ID and INDEX.OB assumptions, these might not be the correct way to subset the data")
    
    ## Following is outcome-specific code
    if(!is.null(COLUMNS$Drop)){
      MATCH <- match(x=sprintf("%s.DROP",OUTCOME), table=COLUMNS$Drop )
      if( !is.na(MATCH) ) {
        WHICH$KEEP <- !DATA[,COLUMNS$Drop] ## above we specify in terms of which rows to drop, so we must negate to keep those we want to KEEP
        cat("Outcome specific subsetting:",OUTCOME," (dropping ",sum(!WHICH$KEEP,na.rm=TRUE)," rows)\n")
      } else {
        WHICH$KEEP <- rep(TRUE,NROW(DATA))
      }
    } else {
      WHICH$KEEP <- rep(TRUE,NROW(DATA))
    }
    
    
    
    ##
    ## Check for NAs in Outcome, Covariates, Index and Drop columns (not Additional, since they do not impact fitting by definition)
    #WHICH$VALID <- Reduce(`&`, lapply( DATA[c(OUTCOME,unlist( attr(DATA,"columns")[c("Covariates", "Index", "Drop")] ) )], function(X){!is.na(X)} ) )
    WHICH$VALID <- Reduce(`&`, lapply( DATA[c(OUTCOME,unlist( attr(DATA,"columns")[c("Covariates", "Index")] ) )], function(X){!is.na(X)} ) )
    
    #WHICH.COLUMNS <- c( OUTCOME, unlist( attr(DATA,"columns")[c("Covariates", "Additional", "Index", "Drop")] ) ) ## note explicitly including OUTCOME
    WHICH.COLUMNS <- c( OUTCOME, unlist( attr(DATA,"columns")[c("Covariates", "Additional", "Index")] ) ) ## note explicitly including OUTCOME
    
    
    
    SUBSET <- droplevels( DATA[ Reduce( `&`, WHICH ), WHICH.COLUMNS ] )
    
    cat( "Subset", PATHS.LIST$PATH, "has", NROW(SUBSET), "rows.\n")
    
    attributes(SUBSET) <- c( attributes(SUBSET), attributes(DATA)[c("columns", "tag","Transformations")] )
    
    attr(SUBSET,"DATA.WHICH.LIST") <- WHICH
    
    ## Set the per-SUBSET trasnformation names for the Y-variable
    ## NOTE: we could imagine doing the outcome transformations within this for-loop
    ##       but since it is common to all outcomes, might as well do it above
    ##       (hence the need for thse lines below to 'fix' the Y-variable name)
    attr(SUBSET,"Transformations")[["Y"]]$OriginalName <- sub("Transformed","",OUTCOME)
    attr(SUBSET,"Transformations")[["Y"]]$TransformedName <- OUTCOME
    
    saveRDS(object=SUBSET, file=file.path(PATHS.LIST$PATH,"SUBSET.rds"))
    
    
    ##
    ## Generate model sets
    ##
    cat("Generating models...\n")
    
    
    ## NOTE: FAMILY.SET allows us to explore multiple gamlss outcome distributions, later scripts will select the 'best' (via AIC/BIC/etc)
    FAMILY.SET <- trimws(strsplit(Sys.getenv("MODEL_FAMILY_SET", unset="GGalt"), ",", fixed=TRUE)[[1]])
    FAMILY.SET <- FAMILY.SET[nzchar(FAMILY.SET)]
    if (length(FAMILY.SET) == 0) {
        stop("MODEL_FAMILY_SET did not contain any valid family names.")
    }
    FP.SET <- matrix(c(1,1,0,
                       2,1,0,
                       2,2,0,
                       3,1,0,
                       3,2,0,
                       3,3,0),
                     byrow=TRUE,ncol=3,dimnames=list(NULL,c("mu","sigma","nu")))
    FP.SET <- Filter.FP.Set(FP.SET)
    
    RANDOM.SET <- Build.Study.Random.Set()
    row.names(RANDOM.SET) <- LETTERS[1:NROW(RANDOM.SET)]
    RANDOM.STR <- c(""," + random(Study)")
    
    for( lFAM in FAMILY.SET ) { ## loop to search multiple outcome distributions
      
      for( iFP in 1:NROW(FP.SET) ) {
        
        for( iRAND in 1:NROW(RANDOM.SET) ) {
          
          MODEL.NAME <- paste0("baseFO",paste0(FP.SET[iFP,],collapse=""),"R",paste0(RANDOM.SET[iRAND,],collapse=""))
          
          MODEL <- list(covariates=list("Y"=OUTCOME, ## The Outcome
                                        "X"="AgeTransformed", ## The main X-variable (continuous) for plotting against Y
                                        "ID"="SubID", ## Subject-level ID, will be superceded by INDEX.ID in later scripts
                                        "BY"="Sex", ## factor columns to stratify plots (and implicitly within the model)
                                        "COND"="dx", ## should be all equal to base case in fitted SUBSET
                                        "OTHER"=EXTRA.FIXED$names,
                                        "RANEF"="Study"),
                        family=lFAM,
                        #contrasts=list("Sex"="contr.sum"),
                        # contrasts=list("EulerNumber"="contr.sum"), ## (*1*) Make intercept interpretation as mean fs_version
                        stratify=c("Study","Sex"),
                        mu   =if(FP.SET[iFP,"mu"]>0){
                          sprintf("%s ~ 1 + Sex%s  + fp(AgeTransformed,npoly = %i)%s",
                                  OUTCOME,
                                  Extra.Fixed.Term(EXTRA.FIXED, "mu"),
                                  FP.SET[iFP,"mu"],
                                  RANDOM.STR[RANDOM.SET[iRAND,"mu"]+1])
                        } else {
                          sprintf("%s ~ 1 + Sex%s%s",
                                  OUTCOME,
                                  Extra.Fixed.Term(EXTRA.FIXED, "mu"),
                                  RANDOM.STR[RANDOM.SET[iRAND,"mu"]+1])
                        },
                        sigma=if(FP.SET[iFP,"sigma"]>0){
                          sprintf("%s ~ 1 + Sex%s + fp(AgeTransformed,npoly = %i)%s",
                                  OUTCOME,
                                  Extra.Fixed.Term(EXTRA.FIXED, "sigma"),
                                  FP.SET[iFP,"sigma"],
                                  RANDOM.STR[RANDOM.SET[iRAND,"sigma"]+1])
                        } else {
                          sprintf("%s ~ 1 + Sex%s%s",
                                  OUTCOME,
                                  Extra.Fixed.Term(EXTRA.FIXED, "sigma"),
                                  RANDOM.STR[RANDOM.SET[iRAND,"sigma"]+1])
                        },
                        nu   =if(FP.SET[iFP,"nu"]>0){
                          sprintf("%s ~ 1%s + fp(AgeTransformed,npoly = %i)%s",
                                  OUTCOME,
                                  Extra.Fixed.Term(EXTRA.FIXED, "nu"),
                                  FP.SET[iFP,"nu"],
                                  RANDOM.STR[RANDOM.SET[iRAND,"nu"]+1])
                        } else {
                          sprintf("%s ~ 1%s%s",
                                  OUTCOME,
                                  Extra.Fixed.Term(EXTRA.FIXED, "nu"),
                                  RANDOM.STR[RANDOM.SET[iRAND,"nu"]+1])
                        },
                        inc.fp=TRUE)
          
          saveRDS(object=MODEL,file=file.path(PATHS.LIST$MODEL,sprintf("%s.%s.fp.rds",MODEL.NAME,lFAM)))
        }
      }
    }
  }
}

print( warnings() ) ## print any warnings from the code
