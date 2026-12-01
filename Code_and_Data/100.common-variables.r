##
## Set up common variables across scripts
##

Infer.Model.Group <- function(DataTag="") {
    ENV.GROUP <- Sys.getenv("MODEL_GROUP", unset="")
    if( nzchar(ENV.GROUP) ) {
        return(ENV.GROUP)
    }

    if( grepl("Chinese", DataTag, ignore.case=TRUE) ) {
        return("Chinese")
    }
    if( grepl("Western", DataTag, ignore.case=TRUE) ) {
        return("Western")
    }
    if( nzchar(DataTag) ) {
        return(DataTag)
    }
    return("default")
}

OUTPUT.LAYOUT <- Sys.getenv("OUTPUT_LAYOUT", unset="grouped")
if( !OUTPUT.LAYOUT %in% c("grouped", "legacy") ) {
    stop(sprintf("Unsupported OUTPUT_LAYOUT: %s", OUTPUT.LAYOUT))
}

CURRENT.DATATAG <- if( exists("DATATAG", inherits=TRUE) ) {
    DATATAG
} else if( exists("DATA.TAG", inherits=TRUE) ) {
    DATA.TAG
} else {
    ""
}

MODEL.GROUP <- if( OUTPUT.LAYOUT == "grouped" ) {
    Infer.Model.Group(CURRENT.DATATAG)
} else {
    ""
}

RDS.DIR <- if( OUTPUT.LAYOUT == "grouped" ) {
    file.path(".", "Model", MODEL.GROUP)
} else {
    file.path(".", "Model")
}

DATA.RDS.DIR <- if( OUTPUT.LAYOUT == "grouped" ) {
    file.path(RDS.DIR, "_DATA")
} else {
    RDS.DIR
}

Build.Subset.Tag <- function(DATATAG, Indexflag) {
    if( OUTPUT.LAYOUT == "grouped" ) {
        return(Indexflag)
    }
    paste0(DATATAG, "_", Indexflag)
}

Build.Subset.Path <- function(DATATAG, Indexflag, Anchor=RDS.DIR) {
    file.path(Anchor, Build.Subset.Tag(DATATAG, Indexflag))
}

Build.Data.Cache.Tag <- function(DATATAG, Indexflag) {
    file.path(DATATAG, Indexflag)
}

Build.Data.Cache.Path <- function(DATATAG, Indexflag, Anchor=DATA.RDS.DIR) {
    file.path(Anchor, Build.Data.Cache.Tag(DATATAG, Indexflag))
}

DTI.GLOBAL.MODALITY <- c(
    GlobalSkeletonMeanFA="FA",
    GlobalSkeletonMeanMD="MD",
    GlobalSkeletonMeanAD="AD",
    GlobalSkeletonMeanRD="RD"
)

## These values are divisors in 211.data-setup (Y / ZZScore).
## FA is already O(1), while MD/AD/RD are O(1e-3), so use 0.001 to lift
## diffusivities into a stabler numeric range for fitting.
DTI.ZZSCORE.BY.MODALITY <- c(
    FA=1,
    MD=0.001,
    AD=0.001,
    RD=0.001
)
# DTI.ZZSCORE.BY.MODALITY <- c(
#     FA=1,
#     MD=1,
#     AD=1,
#     RD=1
# )
