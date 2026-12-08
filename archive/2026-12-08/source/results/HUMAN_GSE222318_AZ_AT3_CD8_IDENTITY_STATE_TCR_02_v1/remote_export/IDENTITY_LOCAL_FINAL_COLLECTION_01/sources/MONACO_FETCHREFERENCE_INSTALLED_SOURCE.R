function (name, version, path = NA, package = "celldex", cache = cacheDirectory(), 
    overwrite = FALSE, realize.assays = FALSE, ...) 
{
    version_path <- saveVersion(package, name, version, cache = cache, 
        overwrite = overwrite)
    obj_path <- version_path
    if (!is.na(path)) {
        obj_path <- file.path(version_path, gsub("/*$", "", path))
    }
    old <- altReadObjectFunction(cdLoadObject)
    on.exit(altReadObjectFunction(old))
    altReadObject(obj_path, celldex.realize.assays = realize.assays, 
        ...)
}
