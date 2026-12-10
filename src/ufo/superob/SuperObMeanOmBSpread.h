/*
 * (C) Copyright 2026 NOAA/PSL
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#ifndef UFO_SUPEROB_SUPEROBMEANOMBSPREAD_H_
#define UFO_SUPEROB_SUPEROBMEANOMBSPREAD_H_

#include <string>
#include <vector>

#include "oops/util/parameters/Parameter.h"

#include "ufo/superob/SuperObBase.h"

namespace ufo {

/// Parameters associated with the SuperObMeanOmBSpread class.
class SuperObMeanOmBSpreadParameters : public SuperObParametersBase {
  OOPS_CONCRETE_PARAMETERS(SuperObMeanOmBSpreadParameters, SuperObParametersBase)

 public:
  /// Minimum number of valid observations in a record for the spread to be computed.
  /// Records with fewer observations have their spread set to zero.
  oops::Parameter<int> minObsForSpread{"minimum number of observations for spread", 3, this};

  /// Upper bound applied to the spread. A negative value means no bound.
  oops::Parameter<float> maxSpread{"maximum spread", -1.0f, this};

  /// Group in which the spread is saved, under the name of the filter variable.
  oops::Parameter<std::string> spreadGroup{"spread group", "SuperObSpread", this};
};

/// \brief Superob computation that also saves the spread of the innovations.
///
/// For each record consisting of N observations O and background values B,
/// a superob S is computed as in `mean OmB`:
///
/// S = B_l + sum_{k = 1}^{N} (O_k - B_k) / N
///
/// where B_l is the background value at the superob location (the first location
/// in the record with a passing QC flag).
///
/// In addition, the sample standard deviation of (O - B) within the record (N - 1 in the
/// denominator) is saved at the superob location in `<spread group>/<variable>`.
/// It is set to zero if N is smaller than `minimum number of observations for spread`,
/// and capped at `maximum spread` if that is non-negative. It can be combined with the
/// existing observation error in a subsequent filter, e.g. using ObsFunction/Arithmetic.
class SuperObMeanOmBSpread : public SuperObBase {
 public:
  typedef SuperObMeanOmBSpreadParameters Parameters_;

  explicit SuperObMeanOmBSpread(const Parameters_ &,
                                const ObsFilterData &,
                                const std::vector<bool> &,
                                const Variables &,
                                const ioda::ObsDataVector<int> &,
                                std::vector<std::vector<bool>> &);
  ~SuperObMeanOmBSpread() {}

 private:
  /// Compute superobs and spreads for each record.
  void computeSuperOb(const std::vector<std::size_t> &,
                      const std::vector<float> &,
                      const std::vector<float> &,
                      const ioda::ObsDataRow<int> &,
                      std::vector<float> &,
                      std::vector<bool> &) const override;

  /// Save the spread to the ObsSpace.
  void saveAuxiliaryVariables(const std::string & variableName) const override;

  Parameters_ options_;

  /// Spread of (O - B) at each superob location for the current filter variable.
  mutable std::vector<float> spread_;
};

}  // namespace ufo

#endif  // UFO_SUPEROB_SUPEROBMEANOMBSPREAD_H_
