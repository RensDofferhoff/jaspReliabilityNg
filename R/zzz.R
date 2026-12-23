#' Module descriptor for `jaspReliabilityNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name    = "jaspReliabilityNg",
  version = "0.1.0",
  analyses = list(
    reliabilityUnidimensionalFrequentist  = reliabilityUnidimensionalFrequentist,
    reliabilityMultidimensionalFrequentist = reliabilityMultidimensionalFrequentist,
    intraclassCorrelation                 = intraclassCorrelation,
    raterAgreement                        = raterAgreement,
    blandAltman                           = blandAltman,
    standardErrorOfMeasurement            = standardErrorOfMeasurement,
    reliabilityUnidimensionalBayesian     = reliabilityUnidimensionalBayesian,
    reliabilityMultidimensionalBayesian   = reliabilityMultidimensionalBayesian,
    raterAgreementBayesian                = raterAgreementBayesian
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
