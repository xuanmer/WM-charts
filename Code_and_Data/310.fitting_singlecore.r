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
if (length(args) >= 3) {
    DATATAG <- args[1] # e.g. "CCBD_bl"
    Indexflag <- args[2] # e.g. "Left.CorticospinalTract.FA"
    Id <- as.integer(args[3]) # Choose which model
} else {
    DEFAULTS <- list(
        DATATAG = "CCBD_bl",
        Indexflag = "Left.CorticospinalTract.FA",
        Id = 1L
    )
    DATATAG <- DEFAULTS$DATATAG
    Indexflag <- DEFAULTS$Indexflag
    Id <- DEFAULTS$Id
    warning(
        paste0(
            "Running interactively via source() without 3 command-line args; using defaults:\n",
            "  DATATAG=", DATATAG, "\n",
            "  Indexflag=", Indexflag, "\n",
            "  Id=", Id, "\n",
            "To override: run via Rscript with 3 args."
        )
    )
}
if (is.na(Id) || length(Id) != 1) {
    stop("Id is missing/NA. Run via: Rscript 310.fitting_singlecore.r DATATAG Indexflag Id")
}

## COMMON LIBRARIES AND FUNCTIONS
source("100.common-variables.r")
source("101.common-functions.r")


source("300.variables.r")
source("301.functions.r")

## SCRIPT SPECIFIC FUNCTIONS
if( 1 ) {


    if( exists("GAMLSS.CTRL") ) {
        cat("WARNING: GAMLSS.CTRL is already defined, within 310-fitting script we are over-writing it to maximise the chance of convergence.\n")
    }
    GAMLSS.CTRL <- gamlss.control(n.cyc=400)
    ## long tail for some iterations, since we only need to do this
    ## once (and use INIT within the bootstrapping) it is justified to
    ## have a large maximum iteration limit.
    ##
    ## Within the bootstraps we use the 'best' fit to seed, so expect
    ## to converge quicker
    ## Also, within the bootstrap we have a lower iteration limit
    ## because we expect some bootstrap replicates to be unstable
    ## (ie. not converge/fit)
}
## SCRIPT CODE
##
##
if( 1 ) { ## this block fits all models (and associated bfp-versions)
    Print.Disclaimer( )

    ##
    ## make fitting list
	    TO.FIT <- list()
	    COUNTER <- 1
	    for( lset in FITTING.SET ) {
	        PATHS.LIST <- Create.Folders( lset )
	        MODEL.SET <- Find.Models.To.Fit( PATHS.LIST )
	        for( lmod in MODEL.SET ) {
	            TO.FIT[[COUNTER]] <- list(subset=lset,model=lmod)
	            STR <- sprintf("[%3i] %s %s",COUNTER,lset,lmod)
	            cat( STR, "\n" )
	            COUNTER <- COUNTER + 1
	        }
	    }
	    if (length(TO.FIT) == 0) {
	        stop("No models found to fit. Check that the subset folder exists and contains candidate models under MODEL/ (run 211.data-setup first).")
	    }
	    
	    ## single job
	    if (Id > 0 && Id <= length(TO.FIT)) {
	        cat("Fitting model", Id, "of", length(TO.FIT), "\n")
	        Fit.Function(idx=Id, List=TO.FIT)
    } else {
        stop(paste("Invalid Id:", Id, ". Must be between 1 and", length(TO.FIT)))
    }

}

print( warnings() ) ## print any warnings from the code
