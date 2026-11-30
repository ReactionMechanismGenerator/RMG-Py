#!/usr/bin/env python3

###############################################################################
#                                                                             #
# RMG - Reaction Mechanism Generator                                          #
#                                                                             #
# Copyright (c) 2002-2026 Prof. William H. Green (whgreen@mit.edu),           #
# Prof. Richard H. West (r.west@neu.edu) and the RMG Team (rmg_dev@mit.edu)   #
#                                                                             #
# Permission is hereby granted, free of charge, to any person obtaining a     #
# copy of this software and associated documentation files (the 'Software'),  #
# to deal in the Software without restriction, including without limitation   #
# the rights to use, copy, modify, merge, publish, distribute, sublicense,    #
# and/or sell copies of the Software, and to permit persons to whom the       #
# Software is furnished to do so, subject to the following conditions:        #
#                                                                             #
# The above copyright notice and this permission notice shall be included in  #
# all copies or substantial portions of the Software.                         #
#                                                                             #
# THE SOFTWARE IS PROVIDED 'AS IS', WITHOUT WARRANTY OF ANY KIND, EXPRESS OR  #
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,    #
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE #
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER      #
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING     #
# FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER         #
# DEALINGS IN THE SOFTWARE.                                                   #
#                                                                             #
###############################################################################

"""
Tests for writing RMS (.rms) mechanism files, in rmgpy/yaml_rms.py.

Tests marked ``rms`` load Julia and ReactionMechanismSimulator, so they are left out of
``make test`` (unit tests) and run with ``make test-rms`` or ``make test-all``. They are
skipped when juliacall is not installed (see test/conftest.py).
"""

import pytest
import yaml

import rmgpy.constants as constants
from rmgpy.kinetics import ArrheniusChargeTransfer, SurfaceChargeTransfer
from rmgpy.molecule import Molecule
from rmgpy.reaction import Reaction
from rmgpy.species import Species
from rmgpy.thermo import ThermoData
from rmgpy.yaml_rms import charge_transfer_to_arrheniusq_dict, obj_to_dict


def make_surface_charge_transfer(V0=(-0.5, "V")):
    return SurfaceChargeTransfer(A=(2.5e10, "m^3/(mol*s)"), n=0.0, Ea=(50.0, "kJ/mol"), V0=V0,
                                 alpha=0.5, electrons=-1, Tmin=(200, "K"), Tmax=(3000, "K"))


def make_arrhenius_charge_transfer():
    # T0 != 1 K, so that the writer must fold T0 into A for RMS
    return ArrheniusChargeTransfer(A=(1.0e8, "m^3/(mol*s)"), n=1.5, Ea=(30.0, "kJ/mol"), V0=(0.2, "V"),
                                   alpha=0.4, electrons=-1, T0=(298.0, "K"))


def rms_barrier(rms_dict, phi):
    """The barrier that RMS's Arrheniusq evaluates (before its max(0, dGrxn, barrier) floor), in J/mol."""
    return rms_dict["Ea"] + rms_dict["q"] * constants.F * (phi - rms_dict["V0"])


class TestChargeTransferKineticsToRMS:
    """Writing ArrheniusChargeTransfer and SurfaceChargeTransfer kinetics as RMS Arrheniusq."""

    @pytest.mark.parametrize("make_kinetics", [make_surface_charge_transfer, make_arrhenius_charge_transfer])
    def test_kinetics_are_not_modified(self, make_kinetics):
        """
        Writing must not change the kinetics object, which is usually a reaction in the live
        RMG model (RMSWriter writes the core every iteration). It used to call change_v0(0.0).
        """
        kinetics = make_kinetics()
        before = repr(kinetics)
        obj_to_dict(kinetics, [], [])
        assert repr(kinetics) == before
        # and writing it again gives the same entry
        assert obj_to_dict(kinetics, [], []) == obj_to_dict(make_kinetics(), [], [])

    def test_surface_charge_transfer_written_at_its_reference_potential(self):
        kinetics = make_surface_charge_transfer()
        d = obj_to_dict(kinetics, [], [])
        assert d["type"] == "Arrheniusq"
        assert d["A"] == pytest.approx(2.5e10)
        assert d["n"] == 0.0
        assert d["Ea"] == pytest.approx(50.0e3)
        assert d["V0"] == pytest.approx(-0.5)
        assert d["q"] == pytest.approx(0.5 * -1)
        # at the reference potential, the RMS barrier is the stored Ea
        assert rms_barrier(d, -0.5) == pytest.approx(50.0e3)

    def test_arrhenius_charge_transfer_folds_t0_into_a(self):
        kinetics = make_arrhenius_charge_transfer()
        d = obj_to_dict(kinetics, [], [])
        assert d["V0"] == pytest.approx(0.2)
        assert d["Ea"] == pytest.approx(30.0e3)
        # RMS uses A*T^n, RMG uses A*(T/T0)^n
        for T in (300.0, 500.0, 1000.0):
            assert d["A"] * T ** d["n"] == pytest.approx(1.0e8 * (T / 298.0) ** 1.5)

    def test_missing_reference_potential_raises(self):
        with pytest.raises(ValueError):
            charge_transfer_to_arrheniusq_dict(make_surface_charge_transfer(V0=None))


class TestChargeTransferReactionToRMS:
    """Writing a charge-transfer Reaction whose kinetics have no reference potential yet."""

    def setup_class(self):
        proton = Species(
            label="proton",
            molecule=[Molecule().from_adjacency_list("1 H u0 p0 c+1")],
            thermo=ThermoData(Tdata=([300, 400, 500, 600, 800, 1000, 1500], "K"),
                              Cpdata=([3.4475, 3.4875, 3.497, 3.5045, 3.5405, 3.6095, 3.86], "cal/(mol*K)"),
                              H298=(0, "kcal/mol"), S298=(15.6165, "cal/(mol*K)")))
        ch2x = Species(
            label="CH2X",
            molecule=[Molecule().from_adjacency_list("""
                1 C u0 p0 c0 {2,S} {3,S} {4,D}
                2 H u0 p0 c0 {1,S}
                3 H u0 p0 c0 {1,S}
                4 X u0 p0 c0 {1,D}
                """)],
            thermo=ThermoData(Tdata=([300, 400, 500, 600, 800, 1000, 1500], "K"),
                              Cpdata=([28.4959, 36.3588, 42.0219, 46.2428, 52.3978, 56.921, 64.1119], "J/(mol*K)"),
                              H298=(0.654731, "kJ/mol"), S298=(19.8341, "J/(mol*K)"),
                              Cp0=(0.01, "J/(mol*K)"), CpInf=(99.7737, "J/(mol*K)")))
        ch3x = Species(
            label="CH3X",
            molecule=[Molecule().from_adjacency_list("""
                1 C u0 p0 c0 {2,S} {3,S} {4,S} {5,S}
                2 H u0 p0 c0 {1,S}
                3 H u0 p0 c0 {1,S}
                4 H u0 p0 c0 {1,S}
                5 X u0 p0 c0 {1,S}
                """)],
            thermo=ThermoData(Tdata=([300, 400, 500, 600, 800, 1000, 1500], "K"),
                              Cpdata=([37.3325, 44.9406, 51.3613, 56.8115, 65.537, 72.3287, 83.3007], "J/(mol*K)"),
                              H298=(-45.8036, "kJ/mol"), S298=(57.7449, "J/(mol*K)"),
                              Cp0=(0.01, "J/(mol*K)"), CpInf=(124.717, "J/(mol*K)")))
        self.species = [proton, ch2x, ch3x]
        self.names = [s.label for s in self.species]
        # X=CH2 + H+ + e- <=> X-CH3, with V0 left unset (as for rate-rule estimates)
        self.reaction = Reaction(reactants=[proton, ch2x], products=[ch3x], electrons=-1,
                                 kinetics=make_surface_charge_transfer(V0=None))

    def test_reference_potential_defaults_to_reversible_potential(self):
        d = obj_to_dict(self.reaction, self.species, self.names)
        assert d["electronchange"] == 1
        assert d["kinetics"]["V0"] == pytest.approx(self.reaction.get_reversible_potential(300))
        assert d["kinetics"]["Ea"] == pytest.approx(50.0e3)
        # the reaction's own kinetics are left without a reference potential
        assert self.reaction.kinetics.V0 is None


@pytest.mark.rms
class TestChargeTransferRMSRoundTrip:
    """
    The rate RMS reads from a .rms file must equal the rate that to_rms() gives RMS during an RMG
    run. Before this was fixed, they differed by 2*alpha*electrons*F*V0 in the barrier.
    """

    @pytest.mark.parametrize("make_kinetics", [make_surface_charge_transfer, make_arrhenius_charge_transfer])
    def test_rms_file_rate_matches_in_run_rate(self, make_kinetics):
        import rmgpy.rmg.reactionmechanismsimulator_reactors as rms_reactors

        Main = rms_reactors.Main
        parse_kinetics = Main.seval(
            "s -> ReactionMechanismSimulator.fcndict2obj(ReactionMechanismSimulator.YAML.load(s), Dict())")
        evaluate = Main.seval("(k, T, phi) -> k(T=T, phi=phi)")

        in_run = rms_reactors.to_rms(make_kinetics())
        kinetics = make_kinetics()
        from_file = parse_kinetics(yaml.dump(obj_to_dict(kinetics, [], [])))
        for T in (300.0, 600.0):
            for phi in (-1.0, -0.5, 0.0, 0.3):
                assert evaluate(from_file, T, phi) == pytest.approx(evaluate(in_run, T, phi), rel=1e-10)
