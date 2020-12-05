#' Stores and retrieves checkpoints / intermediate result states
#'
#' @param refobj RefphaseOutput object
#' @param checkpoint_folder Optional: folder in which to store intermediate results
#' @export
#' 
put_checkpoint = function(refobj, checkpoint_folder=NULL) {
  path = .make_path(refobj$name, checkpoint_folder)
  saveRDS(refobj, path)
}

#' Stores and retrieves checkpoints / intermediate result states
#'
#' @param name Name of the sample to load
#' @param checkpoint_folder Optional: folder in which to store intermediate results
#' @export
#' 
get_checkpoint = function(name, checkpoint_folder=NULL) {
  path = .make_path(name, checkpoint_folder)
  if (file.exists(path)) {
    message(sprintf("Reading checkpoints at %s.", path))
    result = readRDS(path)
  } else {
    message("No checkpoint found, creating new output object.")
    result = create_refphase_output_object(name)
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
  path = .make_path(refobj$name, checkpoint_folder)
  message(sprintf("Deleting checkpoint file %s.", path))
  file.remove(path)
}

.make_path = function(name, checkpoint_folder) {
  if (is.null(checkpoint_folder)) {
    checkpoint_folder = tempdir()
  }
  path = sprintf("%s/%s.rds", checkpoint_folder, name)
  return(path)  
}

#' Creates empty RefphaseOutput objects
#'
#' @param name Name of the object
#'  
#' 
create_refphase_output_object = function(name) {
  # Prepare RefphaseOutput object
  result = list(
    name = name,             ## the name of the patient / the ID of the run
    joint_segs = NULL,       ## joint segmentation 
    phased_segs = NULL,      ## phased segments
    cn_event_calls = NULL,   ## called copy-number events
    phased_snps = NULL,      ## phased SNPs
    sample_data = NULL,      ## sample information table
    patient_summary = NULL)  ## patient summary
  
  class(result) = 'RefphaseOutput'
  return(result)
}