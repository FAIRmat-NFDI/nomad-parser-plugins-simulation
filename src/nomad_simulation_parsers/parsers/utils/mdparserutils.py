#
# Copyright The NOMAD Authors.
#
# This file is part of NOMAD.
# See https://nomad-lab.eu for further info.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#

from collections.abc import Iterable, Mapping
from typing import Any, overload

import numpy as np
from ase.data import atomic_numbers
from ase.symbols import symbols2numbers
from nomad.units import ureg
from nomad.utils import get_logger
from nomad_file_parser import ArchiveWriter
from nomad_simulations.schema_packages import workflow
from nomad_simulations.schema_packages.atoms_state import (
    AtomsState,
    CGBeadState,
    ParticleState,
)
from nomad_simulations.schema_packages.general import Simulation
from nomad_simulations.schema_packages.model_system import ModelSystem
from nomad_simulations.schema_packages.outputs import (
    TotalEnergy,
    TotalForce,
    TrajectoryOutputs,
)
from nomad_simulations.schema_packages.properties.energies import BaseEnergy
from nomad_simulations.schema_packages.properties.forces import BaseForce

# from runschema.method import Interaction, Model


class MDParser(ArchiveWriter):
    def __init__(self, **kwargs) -> None:
        self.info: dict[str, Any] = {}
        self.cum_max_atoms: int = 2500000
        self.logger = get_logger(__name__)
        self._trajectory_steps: list[int] = []
        self._thermodynamics_steps: list[int] = []
        self._trajectory_steps_sampled: list[int] = []
        self._steps: list[int] = []
        super().__init__(**kwargs)
        self._logger = get_logger(__name__)

    @property
    def logger(self):
        return self._logger

    @logger.setter
    def logger(self, value):
        self._logger = value

    @staticmethod
    def particle_parameters_from_labels(
        labels: Iterable[str | None] | None,
    ) -> list[dict[str, Any]]:
        """Create particle identity parameters from otherwise unqualified labels.

        Label-only formats do not provide enough information to classify individual
        particles independently. Preserve their established collection-wide policy:
        labels describe atoms only when every label is a valid element symbol;
        otherwise they all describe coarse-grained beads.
        """
        label_list = [] if labels is None else list(labels)
        if not label_list:
            return []

        is_atomic = False
        if all(label not in (None, '') for label in label_list):
            try:
                symbols2numbers(label_list)
                is_atomic = True
            except (KeyError, TypeError, ValueError):
                pass

        return [
            {
                'label': label,
                **({'chemical_symbol': label} if is_atomic else {}),
            }
            for label in label_list
        ]

    @staticmethod
    def _valid_mass(mass: Any) -> Any | None:
        """Return a positive finite mass with units, or ``None`` when invalid."""
        if mass is None:
            return None
        try:
            magnitude = mass.magnitude if hasattr(mass, 'magnitude') else mass
            if not np.isfinite(magnitude) or magnitude <= 0:
                return None
            return mass if hasattr(mass, 'units') else float(mass) * ureg.amu
        except (TypeError, ValueError):
            return None

    @classmethod
    @overload
    def particle_states_from_parameters(
        cls,
        parameters: Iterable[Mapping[str, Any]] | None,
        return_type: type[dict[str, Any]],
    ) -> list[dict[str, Any]]: ...

    @classmethod
    @overload
    def particle_states_from_parameters(
        cls,
        parameters: Iterable[Mapping[str, Any]] | None,
        return_type: type[ParticleState] = ParticleState,
    ) -> list[ParticleState]: ...

    @classmethod
    def particle_states_from_parameters(
        cls,
        parameters: Iterable[Mapping[str, Any]] | None,
        return_type: type[dict[str, Any]] | type[ParticleState] = ParticleState,
    ) -> list[dict[str, Any]] | list[ParticleState]:
        """Build particle-state sections or mapping payloads from parser evidence.

        ``chemical_symbol`` must represent an element identity established by the
        parser, rather than a guess from ``label``. Invalid or absent symbols produce
        :class:`CGBeadState` payloads. Numeric masses are interpreted as atomic mass
        units; unit-bearing masses retain their units. Other source properties, such
        as force-field partial charges, are intentionally not copied into intrinsic
        particle-state fields. Set ``return_type`` to ``dict`` for mapping payloads or
        leave it as ``ParticleState`` for concrete metainfo sections.
        """
        if return_type not in (dict, ParticleState):
            raise ValueError('return_type must be dict or ParticleState')

        payloads: list[dict[str, Any]] = []
        if parameters is None:
            return payloads

        for parameter in parameters:
            label = parameter.get('label')
            label = str(label) if label is not None else None
            chemical_symbol = parameter.get('chemical_symbol')
            chemical_symbol = (
                str(chemical_symbol) if chemical_symbol is not None else None
            )

            if chemical_symbol in atomic_numbers:
                payload: dict[str, Any] = {
                    'chemical_symbol': chemical_symbol,
                    'label': label,
                }
            else:
                payload = {'label': label}
                if label:
                    payload['bead_symbol'] = str(label)

            mass = cls._valid_mass(parameter.get('mass'))
            if mass is not None:
                payload['mass'] = mass
            payloads.append(payload)

        if return_type is dict:
            return payloads

        particle_states: list[ParticleState] = []
        for payload in payloads:
            common = {'label': payload.get('label')}
            if payload.get('mass') is not None:
                common['mass'] = payload['mass']
            if 'chemical_symbol' in payload:
                particle_states.append(
                    AtomsState(
                        chemical_symbol=payload.get('chemical_symbol'),
                        **common,
                    )
                )
            else:
                particle_states.append(
                    CGBeadState(
                        bead_symbol=payload.get('bead_symbol'),
                        **common,
                    )
                )
        return particle_states

    @property
    def steps(self) -> list[int]:
        """
        Returns the set of trajectory and thermodynamics steps.
        """
        if not self._steps:
            self._steps = list(set(self.trajectory_steps + self.thermodynamics_steps))
            self._steps.sort()
        return self._steps

    @property
    def trajectory_steps(self) -> list[int]:
        """
        Returns the sampled trajectory steps.
        """
        if not self._trajectory_steps_sampled:
            self._trajectory_steps_sampled = [
                step
                for n, step in enumerate(self._trajectory_steps)
                if n % self.archive_sampling_rate == 0
            ]
        return self._trajectory_steps_sampled

    @trajectory_steps.setter
    def trajectory_steps(self, value: list[int]):
        self._trajectory_steps = list(set(value))
        self._trajectory_steps.sort()
        self.info['n_frames'] = len(self._trajectory_steps)
        self._trajectory_steps_sampled = []

    @property
    def thermodynamics_steps(self) -> list[int]:
        """
        Returns the thermodynamics steps.
        """
        # TODO is it necessary to sample thermodynamics steps
        return self._thermodynamics_steps

    @thermodynamics_steps.setter
    def thermodynamics_steps(self, value: list[int]):
        self._thermodynamics_steps = list(set(value))
        self._thermodynamics_steps.sort()

    @property
    def n_particles(self) -> int:
        return np.amax(self.info.get('n_particles', [0]))

    @n_particles.setter
    def n_particles(self, value: Iterable | int):
        self.info['n_particles'] = [value] if not isinstance(value, Iterable) else value

    @property
    def archive_sampling_rate(self) -> int:
        """
        Returns the sampling rate of saved thermodynamics data and trajectory.
        """
        if self.info.get('archive_sampling_rate') is None:
            n_frames = self.info.get('n_frames', len(self._trajectory_steps))
            n_particles = np.amax(self.n_particles)
            if not n_particles or not n_frames:
                self.info['archive_sampling_rate'] = 1
            else:
                cum_atoms = n_particles * n_frames
                self.info['archive_sampling_rate'] = (
                    1
                    if cum_atoms <= self.cum_max_atoms
                    else -(-cum_atoms // self.cum_max_atoms)
                )
        return self.info['archive_sampling_rate']

    def parse(self, *args, **kwargs):
        self.info = {}
        self.trajectory_steps = []
        self.thermodynamics_steps = []
        self._steps = []
        self._trajectory_steps_sampled = []
        super().parse(*args, **kwargs)

    def parse_trajectory_step(
        self,
        data: dict[str, Any],
        simulation: Simulation,
        model_system: ModelSystem | None = None,
        # representations: AlternativeRepresentation = None,
    ) -> None:
        """
        Create a system section and write the provided data.
        Particle labels are resolved at parse time: if all labels are valid
        element symbols, `AtomsState` instances are created; otherwise generic
        `ParticleState` instances are used (e.g. for coarse-grained beads).
        """
        if simulation is None:
            return
        if (step := data.get('step')) is not None and step not in self.trajectory_steps:
            return

        if model_system is None:
            model_system = ModelSystem()

        lattice_vectors = data.pop('lattice_vectors')
        periodic_boundary_conditions = data.pop('periodic_boundary_conditions')
        # Particle identity is frame-independent, so the caller passes `labels` only
        # for the topology frame; other trajectory frames get no `particle_states`.
        # This avoids storing `n_particles` identity records per frame, which
        # otherwise bloats the archive and the Elasticsearch index doc (see
        # FAIRmat-NFDI/nomad-simulations#474). The shared constructor returns []
        # for missing/empty labels, so no guard is needed.
        particle_labels = data.pop('labels', [])
        dimensions = data.pop('dimensions')

        parameters = self.particle_parameters_from_labels(particle_labels)
        for particle_state in self.particle_states_from_parameters(parameters):
            model_system.particle_states.append(particle_state)

        model_system.lattice_vectors = lattice_vectors
        model_system.periodic_boundary_conditions = periodic_boundary_conditions

        model_system.dimensionality = dimensions

        self.parse_section(data, model_system)
        simulation.model_system.append(model_system)

    def parse_output_step(
        self,
        data: dict[str, Any],
        simulation: Simulation,
        output: TrajectoryOutputs | None = None,
    ) -> bool:
        if self.archive is None:
            return False

        if (
            step := data.get('step')
        ) is not None and step not in self.thermodynamics_steps:
            return False

        if output is None:
            output = TrajectoryOutputs()

        energy_contributions = data.get('total_energies', {}).pop('contributions', {})
        force_contributions = data.get('total_forces', {}).pop('contributions', {})
        self.parse_section(data, output)
        try:
            system_ref_index = self.trajectory_steps.index(output.step)
            output.model_system_ref = simulation.model_system[system_ref_index]
        except Exception:
            self.logger.warning('Could not set system reference in parsing of outputs.')

        if energy_contributions:
            if len(output.total_energies) == 0:
                output.total_energies.append(TotalEnergy())

        for energy_dict in energy_contributions:
            energy = BaseEnergy()
            output.total_energies[-1].contributions.append(energy)
            self.parse_section(energy_dict, energy)

        if force_contributions:
            if len(output.total_forces) == 0:
                output.total_forces.append(TotalForce())

        for force_dict in force_contributions:
            force = BaseForce
            output.total_forces[-1].contributions.append(force)
            self.parse_section(force_dict, force)

        simulation.outputs.append(output)

        return True

    def parse_md_workflow(self, data: dict[str, Any]) -> None:
        """
        Create an md workflow section and write the provided data.
        """
        if self.archive is None:
            return

        sec_workflow = workflow.MolecularDynamics()
        self.parse_section(data, sec_workflow)
        self.archive.workflow2 = sec_workflow

    # TODO Adapt these interaction functions for the new schema
    # def parse_interactions(self, interactions: List[Dict], sec_model: MSection)
    # -> None:
    #     if not interactions:
    #         return

    #     def write_interaction_values(values):
    #         sec_interaction = Interaction()
    #         sec_model.contributions.append(sec_interaction)
    #         sec_interaction.type = current_type
    #         sec_interaction.n_atoms = max(
    #             [len(v) for v in values.get('atom_indices', [[0]])]
    #         )
    #         for key, val in values.items():
    #             quantity_def = sec_interaction.m_def.all_quantities.get(key)
    #             if quantity_def:
    #                 try:
    #                     sec_interaction.m_set(quantity_def, val)
    #                 except Exception:
    #                     self.logger.error('Error setting metadata.',
    #  data={'key': key})

    #     interactions.sort(key=lambda x: x.get('type'))
    #     current_type = interactions[0].get('type')
    #     interaction_values: Dict[str, Any] = {}
    #     for interaction in interactions:
    #         interaction_type = interaction.get('type')
    #         if current_type and current_type != interaction_type:
    #             write_interaction_values(interaction_values)
    #             current_type = interaction_type
    #             interaction_values = {}
    #         interaction_values.setdefault('n_interactions', 0)
    #         interaction_values['n_interactions'] += 1
    #         for key, val in interaction.items():
    #             if key == 'type':
    #                 continue
    #             interaction_values.setdefault(key, [])
    #             interaction_values[key].append(val)
    #     if interaction_values:
    #         write_interaction_values(interaction_values)

    # def parse_interactions_by_type(
    #     self, interactions_by_type: List[Dict], sec_model: Model
    # ) -> None:
    #     for interaction_type_dict in interactions_by_type:
    #         sec_interaction = Interaction()
    #         sec_model.contributions.append(sec_interaction)
    #         self.parse_section(interaction_type_dict, sec_interaction)
    #  # TODO Shift Gromacs and Lammps parsers to use this function as well if possible
