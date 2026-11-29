datacache <- new.env(hash=TRUE, parent=emptyenv())

org.PPhha.eg <- function() showQCData("org.PPhha.eg", datacache)
org.PPhha.eg_dbconn <- function() dbconn(datacache)
org.PPhha.eg_dbfile <- function() dbfile(datacache)
org.PPhha.eg_dbschema <- function(file="", show.indices=FALSE) dbschema(datacache, file=file, show.indices=show.indices)
org.PPhha.eg_dbInfo <- function() dbInfo(datacache)

org.PPhha.egORGANISM <- "Phyllostomus Phha"

.onLoad <- function(libname, pkgname)
{
    ## Connect to the SQLite DB
    dbfile <- system.file("extdata", "org.PPhha.eg.sqlite", package=pkgname, lib.loc=libname)
    assign("dbfile", dbfile, envir=datacache)
    dbconn <- dbFileConnect(dbfile)
    assign("dbconn", dbconn, envir=datacache)

    ## Create the OrgDb object
    sPkgname <- sub(".db$","",pkgname)
    db <- loadDb(system.file("extdata", paste(sPkgname,
      ".sqlite",sep=""), package=pkgname, lib.loc=libname),
                   packageName=pkgname)    
    dbNewname <- AnnotationDbi:::dbObjectName(pkgname,"OrgDb")
    ns <- asNamespace(pkgname)
    assign(dbNewname, db, envir=ns)
    namespaceExport(ns, dbNewname)
        
    packageStartupMessage(AnnotationDbi:::annoStartupMessages("org.PPhha.eg.db"))
}

.onUnload <- function(libpath)
{
    dbFileDisconnect(org.PPhha.eg_dbconn())
}

