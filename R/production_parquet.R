# Shared Parquet and posterior-index invariants; no CSV outputs.
production_countries <- function() {
  strsplit("BFA CIV CMR ETH GHA GIN GMB KEN MDG MRT SEN TZA UGA ZAF"," ")[[1L]]
}

production_jobs <- function(mode) {
  stopifnot(mode %in% c("pilot","full"))
  country_codes <- if (identical(mode,"pilot")) "BFA" else production_countries()
  as.vector(outer(country_codes,c("S1","S2"),
                  function(country_code,specification) paste(specification,country_code,sep="/")))
}

production_key <- function(data,keys) {
  stopifnot(all(keys %in% names(data)),!anyNA(data[keys]),
            !anyDuplicated(data[keys]))
  invisible(TRUE)
}

same_parquet_data <- function(original,reloaded) {
  identical(dim(original),dim(reloaded)) &&
    identical(names(original),names(reloaded)) &&
    all(vapply(names(original),function(column_name) {
      identical(original[[column_name]],reloaded[[column_name]],num.eq=FALSE)
    },logical(1)))
}

write_validated_parquet <- function(data,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  temporary_path <- tempfile("parquet-",tmpdir=dirname(path),fileext=".parquet")
  on.exit(unlink(temporary_path),add=TRUE)
  nanoparquet::write_parquet(data,temporary_path,compression="zstd")
  if (!same_parquet_data(data,nanoparquet::read_parquet(temporary_path))) {
    stop("Parquet round-trip mismatch: ",path)
  }
  if (!file.copy(temporary_path,path,overwrite=TRUE)) stop("Cannot save: ",path)
  path
}
