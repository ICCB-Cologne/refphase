#' Stores and retrieves checkpoints / intermediate result states
#'
#' @param refobj RefphaseOutput object
#' @param checkpoint_folder Optional: folder in which to store intermediate results
#' @export
#' 
put_checkpoint = function(refobj, checkpoint_folder=NULL) {
  path = .make_path(refobj, checkpoint_folder)
  message(sprintf("Writing checkpoint at %s.", path))
  saveRDS(refobj, path)
}

#' Stores and retrieves checkpoints / intermediate result states
#'
#' @param name Name of the sample to load
#' @param checkpoint_folder Optional: folder in which to store intermediate results
#' @export
#' 
get_checkpoint = function(refobj, checkpoint_folder=NULL) {
  path = .make_path(refobj, checkpoint_folder)
  if (file.exists(path)) {
    message(sprintf("Reading checkpoints at %s.", path))
    result = readRDS(path)
  } else {
    message("No checkpoint found.")
    result = refobj
  }
  return(result)
}

#' Stores and retrieves checkpoints / intermediate result states
#'
#' @param refobj RefphaseOutput object for which to delete the checkpoint
#' @param checkpoint_folder Optional: folder in which to store intermediate results
#' @export
#' 
delete_checkpoint = function(refobj, checkpoint_folder=NULL) {
  path = .make_path(refobj, checkpoint_folder)
  message(sprintf("Deleting checkpoint file %s.", path))
  file.remove(path)
}

.make_path = function(refobj, folder) {
  if (is.null(folder)) {
    folder = tempdir()
  }
  prefix = .name_to_prefix(refobj$name)
  path = sprintf("%s/%s_%s.rds", folder, prefix, refobj$hash)
  return(path)  
}

.name_to_prefix = function(name, replacement="") {
  prefix = gsub('[/\\:*?"<>|]', replacement, name) ## remove invalid characters
  return(prefix)
}

#' Creates empty RefphaseOutput objects
#'
#' @param name Name of the object
#'  
#' 
create_refphase_output_object = function(hash, name='<unnamed>') {
  # Prepare RefphaseOutput object
  result = list(
    hash = hash,                ## the md5 hash of the input data (required, this uniquely identifies a refphase run)
    name = name,                ## the name of the patient     
    time_created = Sys.time(),  ## time when this object was created
    time_complete = NULL,       ## time stamp when the refphase run was completed
    input_segs = NULL,          ## input segmentation
    joint_segs = NULL,          ## joint segmentation 
    phased_segs = NULL,         ## phased segments
    cn_event_calls = NULL,      ## called copy-number events
    phased_snps = NULL,         ## phased SNPs
    sample_data = NULL,         ## sample information table
    patient_summary = NULL)     ## patient summary
  
  class(result) = 'RefphaseOutput'
  return(result)
}