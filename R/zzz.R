.onLoad <- function(libname, pkgname)
{
}

.onUnload <- function(libpath)
{
    ## Run pending finalizers while the C code that implements them is loaded.
    gc()
    library.dynam.unload("Bioc.2bit", libpath)
}

