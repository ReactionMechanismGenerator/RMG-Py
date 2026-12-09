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
This file defines functions for outputting the RMG generated mechanism to a .rms yaml file, which can be read by the
Reaction Mechanism Simulator (RMS)
"""

import os
from copy import deepcopy
try:
    from yaml import CDumper as Dumper
except ImportError:
    from yaml import Dumper
import yaml
import logging

from rmgpy.chemkin import load_chemkin_file
from rmgpy.species import Species
from rmgpy.reaction import Reaction
from rmgpy.thermo.nasa import NASAPolynomial, NASA
from rmgpy.thermo.wilhoit import Wilhoit
from rmgpy.kinetics.arrhenius import Arrhenius, PDepArrhenius, MultiArrhenius, MultiPDepArrhenius, ArrheniusChargeTransfer, Marcus
from rmgpy.kinetics.falloff import Troe, ThirdBody, Lindemann
from rmgpy.kinetics.chebyshev import Chebyshev
from rmgpy.data.solvation import SolventData
from rmgpy.kinetics.surface import StickingCoefficient, SurfaceChargeTransfer
from rmgpy.util import make_output_subdirectory


def convert_chemkin_to_rms(chemkin_path, dictionary_path=None, output="chem.rms"):
    if dictionary_path:
        spcs, rxns = load_chemkin_file(chemkin_path, dictionary_path=dictionary_path)
    else:
        spcs, rxns = load_chemkin_file(chemkin_path)
    write_yml(spcs, rxns, path=output)


def write_rms(spcs, rxns, solvent=None, solvent_data=None, path="chem.rms"):
    result_dict = get_mech_dict(spcs, rxns, solvent=solvent, solvent_data=solvent_data)
    with open(path, 'w') as f:
        yaml.dump(result_dict, stream=f, Dumper=Dumper, sort_keys=False)


def get_mech_dict(spcs, rxns, solvent='solvent', solvent_data=None):
    names = [x.label for x in spcs]
    for i,name in enumerate(names): #fix duplicate names
        if names.count(name) > 1:
            names[i] += "-"+str(names.count(name))

    is_surface = False
    for spc in spcs:
        if spc.contains_surface_site():
            is_surface = True
            break
    if not is_surface:
        result_dict = dict()
        result_dict["Units"] = dict()
        result_dict["Phases"] = [dict()]
        result_dict["Phases"][0]["name"] = "phase"
        result_dict["Phases"][0]["Species"] = [obj_to_dict(x, spcs, names=names) for x in spcs]
        result_dict["Reactions"] = [obj_to_dict(x, spcs, names=names) for x in rxns]
        if solvent_data:
            result_dict["Solvents"] = [obj_to_dict(solvent_data, spcs, names=names, label=solvent)]
        return result_dict
    else:
        result_dict = dict()
        result_dict["Units"] = dict()
        result_dict["Phases"] = [dict(),dict()]
        result_dict["Phases"][0]["name"] = "gas"
        result_dict["Phases"][1]["name"] = "surface"
        result_dict["Interfaces"] = [dict()]
        result_dict["Phases"][0]["Species"] = [obj_to_dict(x,spcs,names=names) for x in spcs if not x.contains_surface_site()]
        result_dict["Phases"][1]["Species"] = [obj_to_dict(x,spcs,names=names) for x in spcs if x.contains_surface_site()]
        result_dict["Reactions"] = [obj_to_dict(x, spcs,names=names) for x in rxns]
        if solvent_data:
            result_dict["Solvents"] = [obj_to_dict(solvent_data, spcs, names=names, label=solvent)]
        return result_dict


def get_radicals(spc):
    if spc.molecule[0].to_smiles() == "[O][O]":  # treat oxygen as stable to improve radical analysis
        return 0
    else:
        return spc.molecule[0].multiplicity-1


def charge_transfer_to_arrheniusq_dict(kinetics):
    """
    Return the RMS ``Arrheniusq`` dictionary for an :class:`ArrheniusChargeTransfer` or
    :class:`SurfaceChargeTransfer` kinetics object, for writing to a .rms file.

    RMS evaluates the barrier as ``Ea + q*F*(phi - V0)``, so the rate is written at its own
    reference potential ``V0``, with the same parameters that ``to_rms()`` passes to RMS during
    an RMG run. The kinetics object is not modified: it is usually a reaction in the live model.
    (Before RMS had a ``V0`` field, this function re-referenced the kinetics to 0 V in place by
    calling ``change_v0(0.0)``.)
    """
    if kinetics.V0 is None:
        raise ValueError(f"Cannot write {kinetics!r} to RMS without a reference potential V0. "
                         "Set it first, e.g. with Reaction.set_reference_potential().")
    A = kinetics.A.value_si
    if kinetics.T0.value_si != 1.0:
        # RMS uses A*T^n, i.e. T0 = 1 K
        A /= kinetics.T0.value_si ** kinetics.n.value_si
    return {
        "type": "Arrheniusq",
        "A": A,
        "Ea": kinetics.Ea.value_si,
        "n": kinetics.n.value_si,
        # Keep q consistent with to_rms() in rmgpy/rmg/reactionmechanismsimulator_reactors.py
        "q": kinetics.alpha.value_si * kinetics.electrons.value_si,
        "V0": kinetics.V0.value_si,
    }


def obj_to_dict(obj, spcs, names=None, label="solvent"):
    result_dict = dict()
    if isinstance(obj, Species):
        result_dict["name"] = names[spcs.index(obj)]
        result_dict["type"] = "Species"
        if obj.contains_surface_site():
            result_dict["adjlist"] = obj.molecule[0].to_adjacency_list()
        result_dict["smiles"] = obj.molecule[0].to_smiles()
        result_dict["thermo"] = obj_to_dict(obj.thermo, spcs)
        result_dict["radicalelectrons"] = get_radicals(obj)
        if obj.liquid_volumetric_mass_transfer_coefficient_data:
            result_dict["liquidvolumetricmasstransfercoefficient"] = dict()
            result_dict["liquidvolumetricmasstransfercoefficient"]["type"] = "TemperatureDependentLiquidVolumetricMassTransferCoefficient"
            result_dict["liquidvolumetricmasstransfercoefficient"]["Ts"] = obj.liquid_volumetric_mass_transfer_coefficient_data.Ts
            result_dict["liquidvolumetricmasstransfercoefficient"]["kLAs"] = obj.liquid_volumetric_mass_transfer_coefficient_data.kLAs
        if obj.henry_law_constant_data:
            result_dict["henrylawconstant"] = dict()
            result_dict["henrylawconstant"]["type"] = "TemperatureDependentHenryLawConstant"
            result_dict["henrylawconstant"]["Ts"] = obj.henry_law_constant_data.Ts
            result_dict["henrylawconstant"]["kHs"] = obj.henry_law_constant_data.kHs
        result_dict["comment"] =  obj.thermo.comment
    elif isinstance(obj, NASA):
        result_dict["polys"] = [obj_to_dict(k, spcs) for k in obj.polynomials]
        result_dict["type"] = "NASA"
    elif isinstance(obj, NASAPolynomial):
        result_dict["type"] = "NASApolynomial"
        result_dict["coefs"] = obj.coeffs.tolist()
        result_dict["Tmax"] = obj.Tmax.value_si
        result_dict["Tmin"] = obj.Tmin.value_si
    elif isinstance(obj, Reaction):
        result_dict["reactants"] = [names[spcs.index(x)] for x in obj.reactants]
        result_dict["products"] = [names[spcs.index(x)] for x in obj.products]
        kinetics = obj.kinetics
        if isinstance(kinetics, (ArrheniusChargeTransfer, SurfaceChargeTransfer)) and kinetics.V0 is None:
            # Reference the rate to the reversible potential, as to_rms() does (at 300 K),
            # but on a copy so that the model's kinetics are not changed by writing a file.
            kinetics = deepcopy(kinetics)
            kinetics.V0 = (obj.get_reversible_potential(300), 'V')
        result_dict["kinetics"] = obj_to_dict(kinetics, spcs, names)
        result_dict["type"] = "ElementaryReaction"
        result_dict["radicalchange"] = sum([get_radicals(x) for x in obj.products]) - \
                                       sum([get_radicals(x) for x in obj.reactants])
        result_dict["electronchange"] = -sum([spc.molecule[0].get_net_charge() for spc in obj.products]) + sum([spc.molecule[0].get_net_charge() for spc in obj.reactants])
        result_dict["comment"] = obj.kinetics.comment
    elif isinstance(obj, Arrhenius):
        obj.change_t0(1.0)
        result_dict["type"] = "Arrhenius"
        result_dict["A"] = obj.A.value_si
        result_dict["Ea"] = obj.Ea.value_si
        result_dict["n"] = obj.n.value_si
    elif isinstance(obj, (ArrheniusChargeTransfer, SurfaceChargeTransfer)):
        result_dict.update(charge_transfer_to_arrheniusq_dict(obj))
    elif isinstance(obj, Marcus):
        result_dict["type"] = "Marcus"
        result_dict["A"] = obj.A.value_si
        result_dict["n"] = obj.n.value_si
        result_dict["lmbd_i_coefs"] = obj.lmbd_i_coefs.value_si.tolist()
        result_dict["lmbd_o"] = obj.lmbd_o.value_si
        result_dict["wr"] = obj.wr.value_si
        result_dict["wp"] = obj.wp.value_si
        result_dict["beta"] = obj.beta.value_si
    elif isinstance(obj, StickingCoefficient):
        obj.change_t0(1.0)
        result_dict["type"] = "StickingCoefficient"
        result_dict["A"] = obj.A.value_si
        result_dict["Ea"] = obj.Ea.value_si
        result_dict["n"] = obj.n.value_si
    elif isinstance(obj, PDepArrhenius):
        result_dict["type"] = "PdepArrhenius"
        result_dict["Ps"] = obj.pressures.value_si.tolist()
        result_dict["arrs"] = [obj_to_dict(x, spcs) for x in obj.arrhenius]
    elif isinstance(obj, MultiArrhenius):
        result_dict["type"] = "MultiArrhenius"
        result_dict["arrs"] = [obj_to_dict(x, spcs) for x in obj.arrhenius]
    elif isinstance(obj, MultiPDepArrhenius):
        result_dict["type"] = "MultiPdepArrhenius"
        result_dict["parrs"] = [obj_to_dict(x, spcs) for x in obj.arrhenius]
    elif isinstance(obj, ThirdBody):
        result_dict["type"] = "ThirdBody"
        result_dict["arr"] = obj_to_dict(obj.arrheniusLow, spcs)
        result_dict["efficiencies"] = {spcs[i].label: float(val)
                                       for i, val in enumerate(obj.get_effective_collider_efficiencies(spcs)) if val != 1}
    elif isinstance(obj, Lindemann):
        result_dict["type"] = "Lindemann"
        result_dict["arrhigh"] = obj_to_dict(obj.arrheniusHigh, spcs)
        result_dict["arrlow"] = obj_to_dict(obj.arrheniusLow, spcs)
        result_dict["efficiencies"] = {spcs[i].label: float(val)
                                       for i, val in enumerate(obj.get_effective_collider_efficiencies(spcs)) if val != 1}
    elif isinstance(obj, Troe):
        result_dict["type"] = "Troe"
        result_dict["arrhigh"] = obj_to_dict(obj.arrheniusHigh, spcs)
        result_dict["arrlow"] = obj_to_dict(obj.arrheniusLow, spcs)
        result_dict["efficiencies"] = {spcs[i].label: float(val)
                                       for i, val in enumerate(obj.get_effective_collider_efficiencies(spcs)) if val != 1}
        result_dict["a"] = obj.alpha
        result_dict["T1"] = obj.T1.value_si
        if obj.T2:
            result_dict["T2"] = obj.T2.value_si
        else:
            result_dict["T2"] = 0.0
        result_dict["T3"] = obj.T3.value_si
    elif isinstance(obj, Chebyshev):
        result_dict["type"] = "Chebyshev"
        result_dict["coefs"] = obj.coeffs.value_si.tolist()
        result_dict["Tmin"] = obj.Tmin.value_si
        result_dict["Tmax"] = obj.Tmax.value_si
        result_dict["Pmin"] = obj.Pmin.value_si
        result_dict["Pmax"] = obj.Pmax.value_si
    elif isinstance(obj, Wilhoit):
        result_dict["type"] = "Wilhoit"
        result_dict["coefs"] = [obj.a0, obj.a1, obj.a2, obj.a3]
        result_dict["Cp0"] = obj.Cp0.value_si
        result_dict["Cpinf"] = obj.CpInf.value_si
        result_dict["H0"] = obj.H0.value_si
        result_dict["S0"] = obj.S0.value_si
        result_dict["B"] = obj.B.value_si
    elif isinstance(obj, SolventData):
        result_dict["type"] = "Solvent"
        result_dict["name"] = label
        viscosity = dict()
        viscosity["type"] = "RiedelViscosity"
        viscosity["A"] = float(obj.A)
        viscosity["B"] = float(obj.B)
        viscosity["C"] = float(obj.C)
        viscosity["D"] = float(obj.D)
        viscosity["E"] = float(obj.E)
        result_dict["mu"] = viscosity
    elif obj is None:
        return None
    else:
        raise ValueError("Object of type {} does not have a defined conversion to "
                         "ReactionMechanismSimulator format".format(type(obj)))
    return result_dict


class RMSWriter(object):
    """
    This class listens to a RMG subject
    and writes an rms file with the current state of the RMG model,
    to a rms subfolder.


    A new instance of the class can be appended to a subject as follows:

    rmg = ...
    listener = RMSWriter(outputDirectory)
    rmg.attach(listener)

    Whenever the subject calls the .notify() method, the
    .update() method of the listener will be called.

    To stop listening to the subject, the class can be detached
    from its subject:

    rmg.detach(listener)

    """
    def __init__(self, output_directory='', config=None):
        super(RMSWriter, self).__init__()
        self.output_directory = output_directory
        self.config = config
        make_output_subdirectory(output_directory, 'rms')

    def update(self, rmg):
        if self.config is not None and not self.config.should_write(
                rmg.reaction_model.iteration_num, rmg.is_final_save):
            return
        solvent_data = None
        if rmg.solvent:
            solvent_data = rmg.database.solvation.get_solvent_data(rmg.solvent)
        write_rms(rmg.reaction_model.core.species, rmg.reaction_model.core.reactions, solvent=rmg.solvent, solvent_data=solvent_data,
                  path=os.path.join(self.output_directory, 'rms', 'chem{}.rms').format(len(rmg.reaction_model.core.species)))
