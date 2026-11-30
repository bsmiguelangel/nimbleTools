#' Send completion notification
#'
#' Print the elapsed running time and optionally send a notification by
#' email or through the ntfy app.
#'
#' @param time Numeric value with the elapsed running time in seconds.
#' @param email Logical value indicating whether the notification should be
#'   sent by email (`TRUE`) or through the ntfy app (`FALSE`).
#' @param ntfyAccount Optional email address or ntfy topic used to send the
#'   notification. If `NULL`, no notification is sent.
#' @param model Model name or expression included in the notification message.
#'
#' @returns `NULL`. The function prints the elapsed running time and sends
#'   a notification when requested.
#'
#' @keywords internal
notify <- function(time, email, ntfyAccount, model) {

  if (time < 60) {
    cat(paste0("Elapsed time: ", round(time, 2), " seconds.\n"))
    theMessage <- paste0("NIMBLE has finished running model ", model, " ",
                         format(Sys.time(), "(%b %d, %X)"),
                         " with a total running time of ",
                         round(time, 2), " seconds.")
  } else {
    if (time < 3600) {
      cat(paste0("Elapsed time: ", round(time / 60, 2), " minutes.\n"))
      theMessage <- paste0("NIMBLE has finished running model ", model, " ",
                           format(Sys.time(), "(%b %d, %X)"),
                           " with a total running time of ",
                           round(time / 60, 2), " minutes.")
    } else {
      cat(paste0("Elapsed time: ", round(time / 3600, 2), " hours.\n"))
      theMessage <- paste0("NIMBLE has finished running model ", model, " ",
                           format(Sys.time(), "(%b %d, %X)"),
                           " with a total running time of ",
                           round(time / 3600, 2), " hours.")
    }
  }

  if (is.null(ntfyAccount) & email == TRUE) {
    cat("No email address provided. No notification has been sent.\n")
  }

  if (!is.null(ntfyAccount)) {
    if (email) {
      resul <- try(ntfy::ntfy_send(message = theMessage,
                                   title = "NIMBLE has finished",
                                   topic = "nimbleTools",
                                   email = ntfyAccount))
      if (inherits(resul, "try-error")) {
        cat("ntfy error. The email address may be invalid or the daily email limit may have been reached. Try setting email = FALSE and using the ntfy app.\n")
      }
    } else {
      resul <- try(ntfy::ntfy_send(message = theMessage,
                                   title = "NIMBLE has finished",
                                   topic = ntfyAccount))
      if (inherits(resul, "try-error")) {
        cat("ntfy error. The topic may be invalid or the daily notification limit may have been reached.\n")
      }
    }
  }
}
