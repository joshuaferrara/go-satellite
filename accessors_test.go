package satellite

import "testing"

// ISS (ZARYA) #25544, also used by the parsing specs in the suite test.
const (
	accessorLine1 = "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927"
	accessorLine2 = "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537"
)

func TestAccessorsParseTLE(t *testing.T) {
	sat := ParseTLE(accessorLine1, accessorLine2, "wgs84")

	cases := []struct {
		name string
		got  float64
		want float64
	}{
		{"EpochDays", sat.EpochDays(), 264.51782528},
		{"MeanMotionDot", sat.MeanMotionDot(), -2.182e-05},
		{"MeanMotionDDot", sat.MeanMotionDDot(), 0.0},
		{"BStar", sat.BStar(), -1.1606e-05},
		{"Inclination", sat.Inclination(), 51.6416},
		{"RightAscension", sat.RightAscension(), 247.4627},
		{"Eccentricity", sat.Eccentricity(), 0.0006703},
		{"ArgumentOfPerigee", sat.ArgumentOfPerigee(), 130.536},
		{"MeanAnomaly", sat.MeanAnomaly(), 325.0288},
		{"MeanMotion", sat.MeanMotion(), 15.72125391},
	}
	for _, c := range cases {
		if c.got != c.want {
			t.Errorf("%s() = %v, want %v", c.name, c.got, c.want)
		}
	}

	if sat.Satnum() != 25544 {
		t.Errorf("Satnum() = %d, want 25544", sat.Satnum())
	}
	if sat.EpochYear() != 8 {
		t.Errorf("EpochYear() = %d, want 8", sat.EpochYear())
	}
	// JDSatEpoch is only populated by TLEToSat, so it must be zero here.
	if sat.JDSatEpoch() != 0 {
		t.Errorf("JDSatEpoch() = %v, want 0 before TLEToSat", sat.JDSatEpoch())
	}
}

// Accessors must mirror the underlying fields after full initialization, which
// is the state in which issue #23 needs to read jdsatepoch and friends.
func TestAccessorsTLEToSat(t *testing.T) {
	sat := TLEToSat(accessorLine1, accessorLine2, "wgs84")

	if sat.JDSatEpoch() <= 0 {
		t.Errorf("JDSatEpoch() = %v, want a populated Julian date", sat.JDSatEpoch())
	}

	checks := []struct {
		name      string
		got, want float64
	}{
		{"JDSatEpoch", sat.JDSatEpoch(), sat.jdsatepoch},
		{"MeanMotionDot", sat.MeanMotionDot(), sat.ndot},
		{"MeanMotionDDot", sat.MeanMotionDDot(), sat.nddot},
		{"BStar", sat.BStar(), sat.bstar},
		{"Inclination", sat.Inclination(), sat.inclo},
		{"RightAscension", sat.RightAscension(), sat.nodeo},
		{"Eccentricity", sat.Eccentricity(), sat.ecco},
		{"ArgumentOfPerigee", sat.ArgumentOfPerigee(), sat.argpo},
		{"MeanAnomaly", sat.MeanAnomaly(), sat.mo},
		{"MeanMotion", sat.MeanMotion(), sat.no},
		{"ApogeeAltitude", sat.ApogeeAltitude(), sat.alta},
		{"PerigeeAltitude", sat.PerigeeAltitude(), sat.altp},
		{"EpochDays", sat.EpochDays(), sat.epochdays},
	}
	for _, c := range checks {
		if c.got != c.want {
			t.Errorf("%s() = %v, want %v (underlying field)", c.name, c.got, c.want)
		}
	}

	if sat.Satnum() != sat.satnum {
		t.Errorf("Satnum() = %d, want %d", sat.Satnum(), sat.satnum)
	}
	if sat.EpochYear() != sat.epochyr {
		t.Errorf("EpochYear() = %d, want %d", sat.EpochYear(), sat.epochyr)
	}
	if sat.GravityConstants() != sat.whichconst {
		t.Errorf("GravityConstants() does not match underlying whichconst")
	}
}
