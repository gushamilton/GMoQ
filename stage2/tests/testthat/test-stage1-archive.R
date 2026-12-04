# The decoder fixtures implement the installed command's two-path contract.
# Python tests cover the archive format and byte-for-byte verification itself.
with_stage1_unpack <- function(command, code, path = NULL) {
  vars <- c(GMOQ_UNPACK = command)
  if (!is.null(path)) vars <- c(vars, PATH = path)
  old <- Sys.getenv(names(vars), unset = NA_character_)
  on.exit({
    for (key in names(old)) {
      if (is.na(old[[key]])) Sys.unsetenv(key) else
        do.call(Sys.setenv, setNames(list(old[[key]]), key))
    }
  }, add = TRUE)
  do.call(Sys.setenv, as.list(vars))
  force(code)
}

stage1_archive_fixture <- function() {
  root <- tempfile("stage1 'quoted' \"paths\" ")
  dir.create(root)
  prefix <- file.path(root, "trait 'one' \"two\"")
  taus <- c(0.25, 0.5, 0.75)
  dt <- data.frame(snp_id = c("rs1", "rs2"), chr = "22", bp = 1:2,
                   effect_allele = "A", other_allele = "G", d_resid = c(100, 400),
                   z_tau_0.250 = c(1, -0.5), z_tau_0.500 = c(0.5, 1),
                   z_tau_0.750 = c(-0.5, 0.25), check.names = FALSE)
  plain <- paste0(prefix, ".stage1.tsv")
  utils::write.table(dt, plain, sep = "\t", row.names = FALSE, quote = FALSE)
  gzip <- paste0(plain, ".gz")
  con <- gzfile(gzip, "wt")
  writeLines(readLines(plain), con)
  close(con)
  archive <- paste0(prefix, ".stage1.pco")
  file.copy(plain, archive)

  S0 <- matrix(c(2, 0.5, 0.25, 0.5, 1, 0.5, 0.25, 0.5, 2), 3)
  con <- gzfile(paste0(prefix, ".sigma0.tsv.gz"), "wt")
  utils::write.table(data.frame(chr = "ALL", tau = taus, S0), con,
                     sep = "\t", row.names = FALSE, quote = FALSE)
  close(con)
  analysis <- paste0('"phenotype":"trait","n_samples":200,',
                     '"n_covariates":1,"covariates":["age"],',
                     '"fingerprint":"archive-reader-test"')
  writeLines(paste0('{"sigma0_meta_version":2,"n_taus":3,',
                    '"taus":[0.25,0.5,0.75],"chromosomes":["ALL"],',
                    analysis, '}'), paste0(prefix, ".sigma0.meta.json"))
  cov_meta <- paste0(prefix, ".cov.meta.json")
  writeLines(paste0('{"cov_meta_version":4,"analysis":{', analysis, '}}'), cov_meta)
  list(root = root, plain = plain, gzip = gzip, archive = archive,
       cov_meta = cov_meta, W = cbind(location = 1, scale = qnorm(taus)))
}

stage1_unpack_fixture <- function(root, mode = "copy", name = "decoder 'with' \"quotes\"") {
  command <- file.path(root, name)
  args_file <- file.path(root, "decoder arguments.txt")
  action <- switch(mode,
    copy = '/bin/cp "$1" "$2"',
    fail = 'printf "partial output\\n" > "$2"\necho "archive checksum mismatch" >&2\nexit 7',
    no_output = "exit 0")
  writeLines(c("#!/bin/sh", paste("printf '%s\\n' \"$@\" >", shQuote(args_file)), action),
             command)
  Sys.chmod(command, "0755")
  list(command = command, args_file = args_file)
}

test_that("both readers load archives and infer the original pooled sidecars", {
  skip_on_os("windows")
  x <- stage1_archive_fixture()
  on.exit(unlink(x$root, recursive = TRUE), add = TRUE)
  decoder <- stage1_unpack_fixture(x$root)
  with_stage1_unpack(decoder$command, {
    read_one <- function(path) suppressMessages(param_gwas_from_file(path, x$W))
    read_multi <- function(path) suppressMessages(param_gwas_multi_from_file(
      path, list(normal = x$W), N = 200))
    expect_equal(read_one(x$archive), read_one(x$plain))
    expect_equal(read_one(x$archive), read_one(x$gzip))
    expect_equal(read_multi(x$archive), read_multi(x$plain))
    expect_equal(read_multi(x$archive), read_multi(x$gzip))
    args <- readLines(decoder$args_file)
    expect_identical(args[1], x$archive)
    expect_false(file.exists(args[2]))

    # Both wrappers must require the scan metadata beside the archive, rather
    # than looking beside the temporary decoded TSV or skipping validation.
    unlink(x$cov_meta)
    expect_error(read_one(x$archive), "there is no Stage 1 covariance metadata")
    expect_error(read_multi(x$archive), "there is no Stage 1 covariance metadata")
    expect_false(file.exists(readLines(decoder$args_file)[2]))
  })
})

test_that("the archive decoder is found on PATH and missing decoders are actionable", {
  skip_on_os("windows")
  x <- stage1_archive_fixture()
  on.exit(unlink(x$root, recursive = TRUE), add = TRUE)
  decoder <- stage1_unpack_fixture(x$root, name = "gmoq-unpack")
  with_stage1_unpack("", {
    expect_equal(gmoq:::.read_stage1_file(x$archive), gmoq:::.fread_path(x$plain))
  }, path = paste(x$root, Sys.getenv("PATH"), sep = .Platform$path.sep))
  with_stage1_unpack(file.path(x$root, "missing decoder"), {
    expect_error(gmoq:::.read_stage1_file(x$archive), "GMOQ_UNPACK.*Could not find")
    # Plain and gzip inputs do not need the optional archive decoder.
    expect_equal(gmoq:::.read_stage1_file(x$plain), gmoq:::.fread_path(x$plain))
    expect_equal(gmoq:::.read_stage1_file(x$gzip), gmoq:::.fread_path(x$plain))
  })
})

test_that("decoder errors are checked before reading and partial output is removed", {
  skip_on_os("windows")
  x <- stage1_archive_fixture()
  on.exit(unlink(x$root, recursive = TRUE), add = TRUE)
  decoder <- stage1_unpack_fixture(x$root, mode = "fail")
  local_mocked_bindings(.fread_path = function(...) stop("fread must not be called"))
  with_stage1_unpack(decoder$command, {
    expect_error(gmoq:::.read_stage1_file(x$archive),
                 "exit status 7.*\\narchive checksum mismatch")
    expect_false(file.exists(readLines(decoder$args_file)[2]))
  })
})

test_that("decoded temporary files are removed when the TSV reader fails", {
  skip_on_os("windows")
  x <- stage1_archive_fixture()
  on.exit(unlink(x$root, recursive = TRUE), add = TRUE)
  decoder <- stage1_unpack_fixture(x$root)
  local_mocked_bindings(.fread_path = function(path, ...) {
    expect_true(file.exists(path))
    stop("invalid native TSV")
  })
  with_stage1_unpack(decoder$command, {
    expect_error(gmoq:::.read_stage1_file(x$archive), "invalid native TSV")
    expect_false(file.exists(readLines(decoder$args_file)[2]))
  })
})

test_that("a successful decoder must produce its output file", {
  skip_on_os("windows")
  x <- stage1_archive_fixture()
  on.exit(unlink(x$root, recursive = TRUE), add = TRUE)
  decoder <- stage1_unpack_fixture(x$root, mode = "no_output")
  with_stage1_unpack(decoder$command, {
    expect_error(gmoq:::.read_stage1_file(x$archive), "did not create")
    expect_false(file.exists(readLines(decoder$args_file)[2]))
  })
})
