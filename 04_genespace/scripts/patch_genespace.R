
local({
  ns   <- asNamespace("GENESPACE")
  orig <- get("run_mcscanx", envir = ns)
  txt  <- deparse(orig)

  target <- '"cat %s | grep %s_ | grep :"'
  fixed  <- '"cat %s | grep %s_ | grep : || true"'

  hits <- grep(target, txt, fixed = TRUE)
  if (length(hits) != 1)
    stop("patch_genespace: esperaba 1 coincidencia en run_mcscanx, encontre ",
         length(hits), ". Revisar si cambio la version de GENESPACE.")

  txt[hits] <- sub(target, fixed, txt[hits], fixed = TRUE)
  newFun <- eval(parse(text = paste(txt, collapse = "\n")))
  environment(newFun) <- ns
  assignInNamespace("run_mcscanx", newFun, ns = "GENESPACE")

  chk <- deparse(get("run_mcscanx", envir = asNamespace("GENESPACE")))
  if (!any(grepl("|| true", chk, fixed = TRUE)))
    stop("patch_genespace: el parche no quedo aplicado")
  message("patch_genespace: run_mcscanx() parcheado OK (grep '|| true')")
})
