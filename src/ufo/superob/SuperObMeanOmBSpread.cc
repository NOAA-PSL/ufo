/*
 * (C) Copyright 2026 NOAA/PSL
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "ufo/superob/SuperObMeanOmBSpread.h"

#include <algorithm>
#include <cmath>

namespace ufo {

static SuperObMaker<SuperObMeanOmBSpread> makerSuperObMeanOmBSpread_("mean OmB with spread");

SuperObMeanOmBSpread::SuperObMeanOmBSpread(const Parameters_ & params,
                                           const ObsFilterData & obsdb,
                                           const std::vector<bool> & apply,
                                           const Variables & filtervars,
                                           const ioda::ObsDataVector<int> & flags,
                                           std::vector<std::vector<bool>> & flagged)
  : SuperObBase(params, obsdb, apply, filtervars, flags, flagged),
    options_(params),
    spread_(obsdb_.nlocs(), util::missingValue<float>())
{}

void SuperObMeanOmBSpread::computeSuperOb(const std::vector<std::size_t> & locs,
                                          const std::vector<float> & obs,
                                          const std::vector<float> & hofx,
                                          const ioda::ObsDataRow<int> & flags,
                                          std::vector<float> & superobs,
                                          std::vector<bool> & flagged) const {
  const float missing = util::missingValue<float>();

  // Accumulate in double precision to limit round-off in the variance.
  double sum = 0.0;
  double sumsq = 0.0;
  int count = 0;
  // The superob location is set to the first valid entry in the record.
  int superobloc = -1;

  for (std::size_t jloc : locs) {
    const float obsValue = obs[jloc];
    const float hofxValue = hofx[jloc];
    // Only consider locations which have valid observation and background values
    // and are either passing QC or have been marked as passive.
    if ((flags[jloc] != QCflags::pass && flags[jloc] != QCflags::passive) ||
        obsValue == missing ||
        hofxValue == missing) {
      continue;
    }
    const double innov = static_cast<double>(obsValue) - static_cast<double>(hofxValue);
    sum += innov;
    sumsq += innov * innov;
    count++;
    if (superobloc < 0) {
      superobloc = jloc;
    }
  }
  if (count > 0) {
    const double meanInnovation = sum / count;
    superobs[superobloc] = hofx[superobloc] + static_cast<float>(meanInnovation);
    // The superob location is not flagged.
    flagged[superobloc] = false;

    double spread = 0.0;
    if (count >= std::max(2, options_.minObsForSpread.value())) {
      const double var = (sumsq - count * meanInnovation * meanInnovation) / (count - 1);
      spread = std::sqrt(std::max(var, 0.0));
    }
    const float maxSpread = options_.maxSpread.value();
    if (maxSpread >= 0.0f) {
      spread = std::min(spread, static_cast<double>(maxSpread));
    }
    spread_[superobloc] = static_cast<float>(spread);
  }
}

void SuperObMeanOmBSpread::saveAuxiliaryVariables(const std::string & variableName) const {
  obsdb_.put_db(options_.spreadGroup.value(), variableName, spread_);
  // Reset for the next filter variable.
  std::fill(spread_.begin(), spread_.end(), util::missingValue<float>());
}

}  // namespace ufo
