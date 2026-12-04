
if(!(system.file(package = "renv")) == ""){
  print("Renv_installed")
}else{

  print("Installing_Renv")
  install.packages("renv")
  print("Renv_installed")
}

"Activating_renv"

renv::activate(Y)

"REstoring_renv"

renv::restore(lockfile = "./renv.lock", Y)
