package satellite

// This file exposes read-only accessors for the orbital parameters stored on a
// Satellite. The struct keeps these fields unexported so that the SGP4 port can
// keep the short field names used by the reference implementation, but callers
// frequently need to read values such as the epoch or the Keplerian elements
// (see https://github.com/joshuaferrara/go-satellite/issues/23).
//
// Unit note: the stored values depend on how the Satellite was created.
// After ParseTLE the values are exactly as they appear in the TLE: angles are
// in degrees, the mean motion is in revolutions per day, and JDSatEpoch is
// zero. After TLEToSat (which also runs sgp4init) angular quantities are in
// radians, the mean motion is in radians per minute, and JDSatEpoch is set.

// Satnum returns the NORAD catalog number of the satellite.
func (s Satellite) Satnum() int64 { return s.satnum }

// EpochYear returns the two-digit epoch year parsed from the TLE.
func (s Satellite) EpochYear() int64 { return s.epochyr }

// EpochDays returns the fractional day of the year of the epoch.
func (s Satellite) EpochDays() float64 { return s.epochdays }

// JDSatEpoch returns the Julian date of the satellite epoch. It is populated by
// TLEToSat (and is zero for a Satellite produced by ParseTLE alone).
func (s Satellite) JDSatEpoch() float64 { return s.jdsatepoch }

// MeanMotionDot returns the first derivative of the mean motion (ndot).
func (s Satellite) MeanMotionDot() float64 { return s.ndot }

// MeanMotionDDot returns the second derivative of the mean motion (nddot).
func (s Satellite) MeanMotionDDot() float64 { return s.nddot }

// BStar returns the SGP4 drag term (bstar).
func (s Satellite) BStar() float64 { return s.bstar }

// Inclination returns the orbital inclination (inclo).
func (s Satellite) Inclination() float64 { return s.inclo }

// RightAscension returns the right ascension of the ascending node (nodeo).
func (s Satellite) RightAscension() float64 { return s.nodeo }

// Eccentricity returns the orbital eccentricity (ecco).
func (s Satellite) Eccentricity() float64 { return s.ecco }

// ArgumentOfPerigee returns the argument of perigee (argpo).
func (s Satellite) ArgumentOfPerigee() float64 { return s.argpo }

// MeanAnomaly returns the mean anomaly (mo).
func (s Satellite) MeanAnomaly() float64 { return s.mo }

// MeanMotion returns the mean motion (no).
func (s Satellite) MeanMotion() float64 { return s.no }

// ApogeeAltitude returns the apogee altitude in Earth radii (alta). It is
// populated by sgp4init via TLEToSat.
func (s Satellite) ApogeeAltitude() float64 { return s.alta }

// PerigeeAltitude returns the perigee altitude in Earth radii (altp). It is
// populated by sgp4init via TLEToSat.
func (s Satellite) PerigeeAltitude() float64 { return s.altp }

// GravityConstants returns the gravity model constants the Satellite was
// initialized with.
func (s Satellite) GravityConstants() GravConst { return s.whichconst }
