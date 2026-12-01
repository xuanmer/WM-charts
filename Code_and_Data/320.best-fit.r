rm(list=ls())

## Helper: make the script robust to being run via Rscript from any directory
## or sourced interactively.
Get.Script.Dir <- function() {
    cmdArgs <- commandArgs(trailingOnly = FALSE)
    fileArg <- cmdArgs[grep("^--file=", cmdArgs)]
    if (length(fileArg) > 0) {
        return(normalizePath(dirname(sub("^--file=", "", fileArg[1]))))
    }
    return(tryCatch(normalizePath(dirname(sys.frame(1)$ofile)), error = function(e) getwd()))
}

SCRIPT_DIR <- Get.Script.Dir()
if (!identical(getwd(), SCRIPT_DIR)) {
    setwd(SCRIPT_DIR)
}

args <- commandArgs(TRUE)
if (length(args) >= 2) {
    DATATAG <- args[1] # e.g. "CCBD_bl"
    Indexflag <- args[2] # e.g. "Left.CorticospinalTract.FA"
} else {
    DEFAULTS <- list(
        DATATAG = "CCBD_bl",
        Indexflag = "Left.CorticospinalTract.FA"
    )
    DATATAG <- DEFAULTS$DATATAG
    Indexflag <- DEFAULTS$Indexflag
    warning(
        paste0(
            "Running interactively via source() without 2 command-line args; using defaults:\n",
            "  DATATAG=", DATATAG, "\n",
            "  Indexflag=", Indexflag, "\n",
            "To override: run via Rscript with 2 args."
        )
    )
}

## How to materialize the best-model files in the subset folder.
## The original upstream code supports symlink/copy; this repo did not define LINK.TYPE.
LINK.TYPE <- "copy"

## COMMON LIBRARIES AND FUNCTIONS
source("100.common-variables.r")
source("101.common-functions.r")

source("300.variables.r")
source("301.functions.r")

## SCRIPT SPECIFIC LIBRARIES

## SCRIPT SPECIFIC FUNCTIONS

## SCRIPT CODE
##
##
if( 1 ) { ## this block fits all models (and associated bfp-versions)
    Print.Disclaimer( )
    
    for( lset in FITTING.SET ) {
        cat( "=====", lset, "=====\n" )

        PATHS.LIST <- Create.Folders( lset )
        
        FILES <- list.files( PATHS.LIST$FIT.EXTRACT, pattern="*.rds")
        
        EXTRACT <- list()
        for( lFILE in FILES ) {
            EXTRACT[[lFILE]] <- readRDS(file.path(PATHS.LIST$FIT.EXTRACT,lFILE))
        }

        Logical.Completed <- sapply(EXTRACT,function(X){ if(is.null(X$diagnostics)){TRUE}else{FALSE} })
        Logical.NotFP <- sapply(EXTRACT,function(X){ if(is.null(X$param)){NA}else{!attr(X$param,"model")$inc.fp} })

        if( 1 ) {
            RUNS <- data.frame(row.names=FILES)
            RUNS$Completed <- sapply(EXTRACT,function(X){ if(is.null(X$diagnostics)){TRUE}else{FALSE} })
            RUNS$BIC <- sapply(EXTRACT,function(X){ if(is.null(X$param)){NA}else{X$param$BIC} })
            RUNS$bfp.version <- grepl("bfpNA",row.names(RUNS))
            tmpA <- grep("bfpNA",row.names(RUNS),value=TRUE)
            RUNS[tmpA,"bfp.version.of"] <- row.names(RUNS)[match(sub("bfpNA","fp",tmpA),row.names(RUNS))]
            RUNS$relative.BIC <- RUNS$BIC - min(RUNS$BIC,na.rm=TRUE)

            table(RUNS$bfp.version)

            print(RUNS[with(RUNS,order(Completed,bfp.version,-1*relative.BIC)),])

            ##cat(unlist(attr(EXTRACT[["baseFO330R110.GGalt.bfpNA.rds"]]$param,"model")[c("mu","sigma","nu")]),sep="\n")

            saveRDS(object=RUNS[with(RUNS,order(Completed,bfp.version,-1*relative.BIC)),],
                    file=file.path(PATHS.LIST$FIT.EXTRACT,"run-summary.rds"))
            
        }
        
	        WHICH <- which(Logical.Completed & Logical.NotFP)
	        cat("The following models failed to retrn... check?\n")
	        cat(FILES[which((!Logical.Completed))],"\n",sep="\n")

	        if( length(WHICH) == 0 ) {
	            STOP.MSG <- sprintf("[%s] No completed fp models with valid BIC were found under %s. Inspect run-summary.rds / FIT.EXTRACT for fitting failures (for example, non-positive response values with GGalt).",
	                                lset,
	                                PATHS.LIST$FIT.EXTRACT)
	            stop(STOP.MSG)
	        }
	        
	        BICs <- unlist(sapply( EXTRACT[WHICH], function(X){X$param$BIC} ))
	        if( length(BICs) == 0 || all(!is.finite(BICs)) ) {
	            STOP.MSG <- sprintf("[%s] All completed fp models have missing/invalid BIC under %s.",
	                                lset,
	                                PATHS.LIST$FIT.EXTRACT)
	            stop(STOP.MSG)
	        }
	        BEST.FILE <- names(BICs)[which.min(BICs)]

        sink(file=file.path(PATHS.LIST$FIT.EXTRACT,"BIC-output.txt"), split=TRUE)
        cat( lset, "best (by BIC) is", BEST.FILE, "\n")
        print( BICs - min(BICs) )
        sink(file=NULL)
        
        

        for( LAB in c("FIT.FULL","FIT.EXTRACT","MODEL") ) {

            if( file.exists(file.path(PATHS.LIST$PATH,sprintf("%s.rds",LAB))) ) {
                STR <- sprintf("[%s : %s] Removing existing 'best' model, is this right?",lset,LAB)
                cat(STR,"\n")
                warning(STR)
                file.remove(file.path(PATHS.LIST$PATH,sprintf("%s.rds",LAB)))
            }
            
            if( file.exists(file.path( PATHS.LIST[[ LAB]], BEST.FILE )) ) {
                if( LINK.TYPE=="symlink" ) {
                    file.symlink(from=file.path(LAB,BEST.FILE),
                                 to=file.path(PATHS.LIST$PATH,sprintf("%s.rds",LAB))
                                 )
                } else if ( LINK.TYPE=="copy" ) {
                    file.copy(from=file.path(PATHS.LIST[[ LAB ]],BEST.FILE),
                              to=file.path(PATHS.LIST$PATH,sprintf("%s.rds",LAB))
                              )
                } else {
                    stop("Not implemented hardlinks")                    
                }
            }
        }
    }
}


print( warnings() ) ## print any warnings from the code
