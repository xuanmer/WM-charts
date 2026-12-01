rm(list=ls())

## Predict novel data against an existing age-linear aging model.
##
## Usage:
##   Rscript Tutorial.calc-novel_age-linear.r <MODEL_GROUP> <IndexTag> <NOVEL_CSV> [NOVEL_TAG]
##
## Example:
##   Rscript Tutorial.calc-novel_age-linear.r aging/Chinese_model Right.CorticospinalTract.RD ../aging/Chinese_model/all_test_subsamples_harmonized.csv test_set
##
## Notes:
## - Only supports the current grouped aging model layout.
## - Novel data must come from Study/SITE levels already seen during training.
## - This script does not perform Calc.Expanded(); unseen random-effect levels are a hard error.

Get.Script.Dir <- function() {
    cmdArgs <- commandArgs(trailingOnly = FALSE)
    fileArg <- cmdArgs[grep("^--file=", cmdArgs)]
    if (length(fileArg) > 0) {
        return(normalizePath(dirname(sub("^--file=", "", fileArg[1]))))
    }
    return(tryCatch(normalizePath(dirname(sys.frame(1)$ofile)), error = function(e) getwd()))
}

CALLER.WD <- normalizePath(getwd(), winslash="/", mustWork=TRUE)
SCRIPT_DIR <- Get.Script.Dir()
if (!identical(getwd(), SCRIPT_DIR)) {
    setwd(SCRIPT_DIR)
}

Usage <- function() {
    cat(
        "Usage:\n",
        "  Rscript Tutorial.calc-novel_age-linear.r <MODEL_GROUP> <IndexTag> <NOVEL_CSV> [NOVEL_TAG]\n",
        "\n",
        "MODEL_GROUP must exist under Code_and_Data/Model, for example:\n",
        "  aging/Chinese_model\n",
        "  aging/Western_comparison_model\n",
        "  aging/Chinese_model_noStudy\n",
        "  aging/Western_comparison_model_noStudy\n",
        sep=""
    )
}

Is.Absolute.Path <- function(Path) {
    grepl("^(/|[A-Za-z]:[/\\\\])", Path)
}

Resolve.Input.Path <- function(Path) {
    if (Is.Absolute.Path(Path)) {
        return(normalizePath(Path, winslash="/", mustWork=TRUE))
    }
    CANDIDATES <- c(file.path(CALLER.WD, Path), file.path(SCRIPT_DIR, Path), Path)
    for (localPATH in CANDIDATES) {
        if (file.exists(localPATH)) {
            return(normalizePath(localPATH, winslash="/", mustWork=TRUE))
        }
    }
    stop(sprintf("Input path does not exist: %s", Path))
}

Trim.Char <- function(X) {
    trimws(as.character(X))
}

Normalise.Sex <- function(X) {
    LOCAL <- Trim.Char(X)
    OUT <- LOCAL
    OUT[LOCAL %in% c("0", "F", "f", "Female", "female", "FEMALE")] <- "Female"
    OUT[LOCAL %in% c("1", "M", "m", "Male", "male", "MALE")] <- "Male"
    OUT
}

Default.Novel.Tag <- function(Path) {
    tools::file_path_sans_ext(basename(Path))
}

Extract.Ranef.Reference <- function(Param) {
    FITTED <- Find.Fitted.Levels(Param)
    if (length(FITTED) == 0) {
        return(list(column=NA_character_, levels=character(0)))
    }

    RANEF.COLS <- unique(unlist(lapply(FITTED, names), use.names=FALSE))
    RANEF.COLS <- RANEF.COLS[!is.na(RANEF.COLS) & nzchar(RANEF.COLS)]

    if (length(RANEF.COLS) == 0) {
        return(list(column=NA_character_, levels=character(0)))
    }
    if (length(RANEF.COLS) != 1) {
        stop(
            sprintf(
                "Prediction script currently supports exactly one random-effect column, found: %s",
                paste(RANEF.COLS, collapse=", ")
            )
        )
    }

    RANEF.COL <- RANEF.COLS[1]
    KNOWN <- unique(unlist(lapply(FITTED, function(X) {
        if (RANEF.COL %in% names(X)) {
            names(X[[RANEF.COL]])
        } else {
            character(0)
        }
    }), use.names=FALSE))

    list(column=RANEF.COL, levels=KNOWN)
}

Coerce.Like.Reference <- function(Data, Reference, Columns) {
    for (LAB in Columns) {
        if (!(LAB %in% names(Data)) || !(LAB %in% names(Reference))) {
            next
        }
        if (is.factor(Reference[[LAB]])) {
            if (LAB == "INDEX.TYPE") {
                Data[[LAB]] <- factor(as.character(Data[[LAB]]), levels=levels(Reference[[LAB]]))
            } else {
                Data[[LAB]] <- factor(as.character(Data[[LAB]]))
            }
        } else if (is.integer(Reference[[LAB]])) {
            Data[[LAB]] <- as.integer(Data[[LAB]])
        } else if (is.numeric(Reference[[LAB]])) {
            Data[[LAB]] <- as.numeric(Data[[LAB]])
        } else if (is.character(Reference[[LAB]])) {
            Data[[LAB]] <- as.character(Data[[LAB]])
        }
    }
    Data
}

BackTransform.Predictions <- function(Data, YTrans, IndexTag) {
    if (is.null(YTrans) || !is.function(YTrans$toOriginal)) {
        return(Data)
    }

    TRANSFORMED.OUTCOME <- sprintf("%sTransformed", IndexTag)
    if (TRANSFORMED.OUTCOME %in% names(Data)) {
        Data[[IndexTag]] <- tryCatch(
            YTrans$toOriginal(Data[[TRANSFORMED.OUTCOME]]),
            error=function(e) Data[[IndexTag]]
        )
    }

    BT.COLS <- grep("^PRED\\.(l025|l250|m500|u750|u975|mean)\\.(pop|wre)$", names(Data), value=TRUE)
    for (LAB in BT.COLS) {
        OUT.LAB <- sprintf("%s.original", LAB)
        Data[[OUT.LAB]] <- tryCatch(
            YTrans$toOriginal(Data[[LAB]]),
            error=function(e) Data[[LAB]]
        )
    }

    Data
}

Describe.Age.Transform <- function(XTrans) {
    if (is.null(XTrans) || !is.function(XTrans$toTransformed)) {
        return("unknown")
    }

    PROBE <- c(1, exp(1))
    VALUE <- tryCatch(
        as.numeric(XTrans$toTransformed(PROBE)),
        error=function(e) numeric(0)
    )
    if (length(VALUE) != length(PROBE) || any(!is.finite(VALUE))) {
        return("custom")
    }
    if (isTRUE(all.equal(VALUE, log(PROBE), tolerance=1e-8))) {
        return("log")
    }
    if (isTRUE(all.equal(VALUE, PROBE, tolerance=1e-8))) {
        return("linear")
    }
    "custom"
}

Slim.Prediction.Output <- function(Data, IndexTag) {
    TRANSFORMED.OUTCOME <- sprintf("%sTransformed", IndexTag)
    FEATURE.COLS <- c(
        IndexTag,
        TRANSFORMED.OUTCOME,
        sprintf("%s.q.pop", TRANSFORMED.OUTCOME),
        sprintf("%s.q.wre", TRANSFORMED.OUTCOME),
        sprintf("%s.normalised", TRANSFORMED.OUTCOME),
        "PRED.l025.pop",
        "PRED.l250.pop",
        "PRED.m500.pop",
        "PRED.u750.pop",
        "PRED.u975.pop",
        "PRED.l025.wre",
        "PRED.l250.wre",
        "PRED.m500.wre",
        "PRED.u750.wre",
        "PRED.u975.wre",
        "PRED.l025.pop.original",
        "PRED.l250.pop.original",
        "PRED.m500.pop.original",
        "PRED.u750.pop.original",
        "PRED.u975.pop.original",
        "PRED.l025.wre.original",
        "PRED.l250.wre.original",
        "PRED.m500.wre.original",
        "PRED.u750.wre.original",
        "PRED.u975.wre.original"
    )
    ID.COLS <- c(
        "eid",
        "SubID",
        "subID",
        "Time",
        "Age",
        "Sex",
        "SITE",
        "Study",
        "Diagnosis",
        "dx",
        "Group",
        "SiteID",
        "RunID",
        "INDEX.ID",
        "INDEX.OB",
        "INDEX.TYPE"
    )
    KEEP.COLS <- unique(c(ID.COLS, FEATURE.COLS))
    KEEP.COLS <- KEEP.COLS[KEEP.COLS %in% names(Data)]
    Data[, KEEP.COLS, drop=FALSE]
}

Write.CSV.UTF8 <- function(Data, Path) {
    write.csv(Data, file=Path, row.names=FALSE, fileEncoding="UTF-8")
}

Prepare.Novel.Data <- function(Raw, IndexTag, Reference.Subset, Reference.Model) {
    YCOL <- Reference.Model$covariates$Y
    XCOL <- Reference.Model$covariates$X
    XTRANS <- attr(Reference.Subset, "Transformations")[["X"]]
    YTRANS <- attr(Reference.Subset, "Transformations")[["Y"]]
    RANEF.COLS <- unlist(Reference.Model$covariates["RANEF"], use.names=FALSE)
    RANEF.COLS <- RANEF.COLS[!is.na(RANEF.COLS) & nzchar(RANEF.COLS)]
    USES.RANEF <- length(RANEF.COLS) > 0

    if (!(IndexTag %in% names(Raw))) {
        stop(sprintf("Novel CSV is missing the target feature column: %s", IndexTag))
    }
    if (!("Age" %in% names(Raw))) {
        stop("Novel CSV is missing required column: Age")
    }
    if (!("Sex" %in% names(Raw))) {
        stop("Novel CSV is missing required column: Sex")
    }
    STUDY.SOURCE <- Sys.getenv("STUDY_SOURCE", unset="auto")
    if (STUDY.SOURCE %in% c("", "auto", "default")) {
        STUDY.SOURCE <- if ("SITE" %in% names(Raw)) "SITE" else if ("Dataset" %in% names(Raw)) "Dataset" else ""
    }
    if (nzchar(STUDY.SOURCE) && STUDY.SOURCE %in% names(Raw)) {
        Raw$Study <- Raw[[STUDY.SOURCE]]
    } else if ("SITE" %in% names(Raw)) {
        Raw$Study <- Raw$SITE
    } else if ("Dataset" %in% names(Raw)) {
        Raw$Study <- Raw$Dataset
    }
    if (USES.RANEF && !("Dataset" %in% names(Raw)) && !("SITE" %in% names(Raw))) {
        stop("Novel CSV must include Dataset or SITE")
    } else if (!("Dataset" %in% names(Raw)) && !("SITE" %in% names(Raw))) {
        Raw$Study <- "NoStudy"
    }
    if (!("SiteID" %in% names(Raw))) {
        if ("SITE" %in% names(Raw)) {
            Raw$SiteID <- Raw$SITE
        } else {
            Raw$SiteID <- Raw$Study
        }
    }
    if (!("SubID" %in% names(Raw))) {
        if ("eid" %in% names(Raw)) {
            Raw$SubID <- Raw$eid
        } else {
            Raw$SubID <- sprintf("Novel_%06d", seq_len(nrow(Raw)))
        }
    }
    if (!("dx" %in% names(Raw))) {
        if ("Diagnosis" %in% names(Raw)) {
            Raw$dx <- Raw$Diagnosis
        } else {
            Raw$dx <- "NC"
        }
    }
    if (!("Group" %in% names(Raw))) {
        if ("Diagnosis" %in% names(Raw)) {
            Raw$Group <- Raw$Diagnosis
        } else {
            Raw$Group <- Raw$dx
        }
    }
    if (!("RunID" %in% names(Raw))) {
        Raw$RunID <- "FirstRun"
    }

    Raw$Age <- as.numeric(Raw$Age)
    Raw[[IndexTag]] <- as.numeric(Raw[[IndexTag]])
    Raw$Sex <- Normalise.Sex(Raw$Sex)
    if (!is.null(XTRANS) && is.function(XTRANS$toTransformed)) {
        Raw[[XCOL]] <- XTRANS$toTransformed(Raw$Age)
    } else {
        Raw[[XCOL]] <- Raw$Age
    }
    Raw[[YCOL]] <- YTRANS$toTransformed(Raw[[IndexTag]])
    Raw$INDEX.ID <- sprintf("NOVEL_%06d", seq_len(nrow(Raw)))
    Raw$INDEX.OB <- 1L
    Raw$INDEX.TYPE <- ifelse(as.character(Raw$dx) == "NC", "NC", "notNC")

    REQUIRED.EXTRA.COLS <- c(IndexTag, "Age", "Sex", "dx", "SubID", "SiteID", "RunID", "Group", "Study")
    REQUIRED.COLS <- unique(c(
        attr(Reference.Subset, "columns")$Index,
        unlist(Reference.Model$covariates),
        REQUIRED.EXTRA.COLS
    ))
    REQUIRED.COLS <- REQUIRED.COLS[!is.na(REQUIRED.COLS) & nzchar(REQUIRED.COLS)]

    MISSING.COLS <- REQUIRED.COLS[!(REQUIRED.COLS %in% names(Raw))]
    if (length(MISSING.COLS) > 0) {
        stop(sprintf("Novel CSV is missing required columns after normalisation: %s", paste(MISSING.COLS, collapse=", ")))
    }

    Raw <- Coerce.Like.Reference(Raw, Reference.Subset, REQUIRED.COLS)

    if (all(is.na(Raw[[IndexTag]]))) {
        stop(sprintf("Novel CSV has no non-missing values for %s", IndexTag))
    }

    Raw
}

args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 3 || length(args) > 4) {
    Usage()
    stop("Expected 3 or 4 arguments")
}

MODEL_GROUP <- args[1]
IndexTag <- args[2]
NOVEL.CSV <- Resolve.Input.Path(args[3])
NOVEL.TAG <- if (length(args) >= 4) args[4] else Default.Novel.Tag(NOVEL.CSV)

MODEL.GROUP.PATH <- file.path(SCRIPT_DIR, "Model", MODEL_GROUP)
if (!dir.exists(MODEL.GROUP.PATH)) {
    stop(sprintf("MODEL_GROUP does not exist under Code_and_Data/Model: %s", MODEL_GROUP))
}

Sys.setenv(OUTPUT_LAYOUT="grouped")
Sys.setenv(MODEL_GROUP=MODEL_GROUP)

source("100.common-variables.r")
source("101.common-functions.r")
source("301.functions.r")

Print.Disclaimer()

PATHS.LIST <- Create.Folders(IndexTag)
REQUIRED.MODEL.FILES <- c("SUBSET.rds", "MODEL.rds", "FIT.EXTRACT.rds")
MISSING.MODEL.FILES <- REQUIRED.MODEL.FILES[!file.exists(file.path(PATHS.LIST$PATH, REQUIRED.MODEL.FILES))]
if (length(MISSING.MODEL.FILES) > 0) {
    stop(
        sprintf(
            "Model artifacts are incomplete under %s. Missing: %s",
            PATHS.LIST$PATH,
            paste(MISSING.MODEL.FILES, collapse=", ")
        )
    )
}
PRIMARY <- Load.Subset.Wrapper(Tag=IndexTag, LSubset=TRUE, LModel=TRUE, LFit=TRUE)

RAW.NOVEL <- read.csv(NOVEL.CSV, stringsAsFactors=FALSE, check.names=FALSE)
NOVEL.DATA <- Prepare.Novel.Data(
    Raw=RAW.NOVEL,
    IndexTag=IndexTag,
    Reference.Subset=PRIMARY$SUBSET,
    Reference.Model=PRIMARY$MODEL
)

RANEF.INFO <- Extract.Ranef.Reference(PRIMARY$FIT.EXTRACT$param)
if (!is.na(RANEF.INFO$column)) {
    if (!(RANEF.INFO$column %in% names(NOVEL.DATA))) {
        stop(sprintf("Novel data is missing random-effect column required by model: %s", RANEF.INFO$column))
    }
    UNKNOWN.LEVELS <- setdiff(
        unique(as.character(NOVEL.DATA[[RANEF.INFO$column]])),
        RANEF.INFO$levels
    )
    UNKNOWN.LEVELS <- UNKNOWN.LEVELS[!is.na(UNKNOWN.LEVELS) & nzchar(UNKNOWN.LEVELS)]
    if (length(UNKNOWN.LEVELS) > 0) {
        stop(
            sprintf(
                "Novel data contains unseen %s levels not present in training: %s",
                RANEF.INFO$column,
                paste(sort(UNKNOWN.LEVELS), collapse=", ")
            )
        )
    }
} else {
    UNKNOWN.LEVELS <- character(0)
}

NOVEL.CLEAN <- ValidateCleanInput(
    IN=NOVEL.DATA,
    Reference.Subset=PRIMARY$SUBSET,
    Reference.Model=PRIMARY$MODEL,
    Reference.Param=PRIMARY$FIT.EXTRACT$param
)

NOVEL.PRED <- Apply.Param(
    NEWData=NOVEL.CLEAN,
    Reference.Holder=NULL,
    FITParam=PRIMARY$FIT.EXTRACT$param,
    Pred.Set=c("l025"=0.025, "l250"=0.250, "m500"=0.5, "u750"=0.750, "u975"=0.975),
    Prefix="",
    Add.Moments=FALSE,
    Add.Normalise=TRUE,
    Add.Derivative=FALSE,
    MissingToZero=TRUE,
    NAToZero=TRUE,
    verbose=FALSE
)

NOVEL.PRED <- BackTransform.Predictions(
    Data=NOVEL.PRED,
    YTrans=attr(PRIMARY$SUBSET, "Transformations")[["Y"]],
    IndexTag=IndexTag
)
NOVEL.PRED.SLIM <- Slim.Prediction.Output(NOVEL.PRED, IndexTag)

OUT.DIR <- file.path(PATHS.LIST$NOVEL, NOVEL.TAG)
if (!dir.exists(OUT.DIR)) {
    dir.create(OUT.DIR, recursive=TRUE)
}

META <- list(
    model_group=MODEL_GROUP,
    feature=IndexTag,
    novel_csv=NOVEL.CSV,
    novel_tag=NOVEL.TAG,
    output_dir=normalizePath(OUT.DIR, winslash="/", mustWork=FALSE),
    ranef_column=RANEF.INFO$column,
    known_ranef_levels=RANEF.INFO$levels,
    unknown_ranef_levels=UNKNOWN.LEVELS,
    rows_input=nrow(RAW.NOVEL),
    rows_output=nrow(NOVEL.PRED),
    csv_columns=names(NOVEL.PRED.SLIM),
    y_scale=attr(PRIMARY$SUBSET, "Transformations")[["Y"]]$Scale,
    age_transform=Describe.Age.Transform(
        attr(PRIMARY$SUBSET, "Transformations")[["X"]]
    ),
    site_validation_passed=(length(UNKNOWN.LEVELS) == 0),
    created_at=as.character(Sys.time())
)

saveRDS(object=NOVEL.PRED, file=file.path(OUT.DIR, "DATA.PRED.rds"))
Write.CSV.UTF8(NOVEL.PRED.SLIM, file.path(OUT.DIR, "DATA.PRED.csv"))
saveRDS(object=META, file=file.path(OUT.DIR, "METADATA.rds"))

cat(sprintf("Prediction complete for %s\n", IndexTag))
cat(sprintf("Novel CSV: %s\n", NOVEL.CSV))
cat(sprintf("Output dir: %s\n", OUT.DIR))
cat(sprintf("Rows written: %i\n", nrow(NOVEL.PRED)))
