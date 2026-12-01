import os
from typing import Any

import numpy as np
import pint
from nomad.datamodel import EntryArchive
from nomad.units import ureg

from nomad_simulation_parsers.schema_packages.quantumespresso import common, gipaw

from ..parser import (
    MainfileTextParser,
    MainfileXMLParser,
    QuantumEspressoArchiveWriter,
)
from .file_parser import GIPAWFileParser


class GIPAWMainfileTextParser(MainfileTextParser):
    def get_gipaw_text(self, source: dict[str, Any]) -> list[dict[str, Any]]:
        out: dict[str, Any] = {}
        # magnetic shieldings
        ms_list = source.get('ms_list', None)
        if ms_list is not None:
            magnetic_shieldings = []
            for atom_data in ms_list:
                values = np.reshape(atom_data[2:], (3, 3))
                FACTOR = 1e-6
                magnetic_shieldings.append(values * FACTOR * ureg('dimensionless'))
            out['magnetic_shieldings'] = [dict(value=m) for m in magnetic_shieldings]

        # magnetic_susceptibilities
        chi_bare_pGv = source.get('chi_bare_pGv', None)
        chi_bare_vGv = source.get('chi_bare_vGv', None)

        if chi_bare_pGv is not None and chi_bare_vGv is not None:
            sus = (chi_bare_pGv + chi_bare_vGv) / 2
            out['magnetic_susceptibilities'] = dict(
                value=sus, value_vgv_approx=chi_bare_vGv, value_pgv_approx=chi_bare_pGv
            )

        # electric_field_gradient
        efg = source.get('efg', None)
        if efg is not None:
            electric_field_gradients = []
            for atom_data in efg:
                values = np.reshape(atom_data[2:], (3, 3))
                electric_field_gradients.append(values)
            out['electric_field_gradients'] = [
                dict(value=item) for item in electric_field_gradients
            ]

        # hyperfine_dipolar
        hd = source.get('hyperfine_dipolar', None)
        if hd is not None:
            hyperfine_dipolar = []
            for atom_data in hd:
                values = np.reshape(atom_data[2:], (3, 3))
                hyperfine_dipolar.append(values)
            out['hyperfine_dipolar'] = [dict(value=item) for item in hyperfine_dipolar]

        # hyperfine_fermi_contact
        hfc = source.get('hyperfine_fermi_contact', None)
        if hfc is not None:
            hyperfine_fermi_contact = []
            for atom_data in hfc:
                values = atom_data[-1]
                hyperfine_fermi_contact.append(values)
            out['hyperfine_fermi_contact'] = [
                dict(value=item) for item in hyperfine_fermi_contact
            ]

        # delta_g_paratec
        delta_g_paratec = source.get('delta_g_total_paratec', None)
        if delta_g_paratec is not None:
            out['delta_g_paratec'] = dict(value=delta_g_paratec)

        # delta_g
        delta_g = source.get('delta_g_total', None)
        if delta_g is not None:
            out['delta_g'] = dict(value=delta_g)

        return [out]


class GIPAWMainfileXMLParser(MainfileXMLParser):
    _job: str | None = None

    @property
    def job(self) -> str | None:
        if self._job is None:
            try:
                self._job = self.data['input']['job']
            except Exception:
                self.logger.warning('Unable to get job from data')
        return self._job

    def get_magnetic_shieldings(self, atom: dict[str, Any]) -> pint.Quantity | None:
        if self.job != 'nmr' or (value := atom.get('__value')) is None:
            return None
        FACTOR = 1e-6
        return np.reshape(value, (3, 3)) * FACTOR * ureg('dimensionless')

    def get_magnetic_susceptibilities(
        self, source: dict[str, Any], **kwargs
    ) -> None | np.ndarray:
        if self.job != 'nmr':
            return None
        name = kwargs.get('name')
        if name is None:
            return None
        if name != 'value':
            value = source.get(name, {}).get('__value')
            return np.reshape(value, (3, 3)) if value is not None else None

        value_vgv = source.get('susceptibility_low', {}).get('__value')
        value_pgv = source.get('susceptibility_high', {}).get('__value')
        if value_vgv is None or value_pgv is None:
            return None
        vgv = np.reshape(value_vgv, (3, 3))
        pgv = np.reshape(value_pgv, (3, 3))
        sus = (vgv + pgv) / 2
        return sus

    def get_efg(self, atom: dict[str, Any]) -> None | np.ndarray:
        if self.job != 'efg' or (value := atom.get('__value')) is None:
            return None
        return np.reshape(value, (3, 3))

    def get_hyperfine_dipolar(self, atom: dict[str, Any]) -> None | np.ndarray:
        if self.job != 'hyperfine' or (value := atom.get('__value')) is None:
            return None
        return np.reshape(value, (3, 3))

    def get_hyperfine_fermi_contact(self, atom: dict[str, Any]) -> float | None:
        if self.job != 'hyperfine':
            return None
        return atom.get('__value')

    def get_delta_g(self, source: dict[str, Any]) -> None | np.ndarray:
        if self.job != 'g-tensor' or (value := source.get('__value')) is None:
            return None
        return np.reshape(value, (3, 3))


class GIPAWArchiveWriter(QuantumEspressoArchiveWriter):
    schema = gipaw
    out_key = common.GIPAW_PROPERTIES_OUT_KEY
    xml_key = common.GIPAW_PROPERTIES_XML_KEY
    _text_parser = GIPAWMainfileTextParser(text_parser=GIPAWFileParser())
    _xml_parser = GIPAWMainfileXMLParser()

    @property
    def mainfile_parser(self) -> MainfileTextParser | MainfileXMLParser | None:
        if self._mainfile_parser is None:
            self._mainfile_parser = super().mainfile_parser
            if self._mainfile_parser is None or self.mainfile is None:
                return None
            basename = self.mainfile.rsplit('.', 1)[0]
            program = self._mainfile_parser.data.get('header', {}).get(
                'program_name_version'
            )
            if program is None:
                # This is an xml mainfile, no futher version check necessary
                return self._mainfile_parser

            # special handling for GIPAW to parse xml if available for version >= 7.4.1
            # check version
            ref_version = (7, 4, 0)
            if (
                tuple(int(v) for v in program[1].split('.') if v.isdecimal())
                >= ref_version
            ):
                # check if xml file exists
                xml_file = f'{basename}.xml'
                if os.path.isfile(xml_file):
                    xml_parser = self._xml_parser
                    self._mainfile_parser = xml_parser
                    xml_parser.filepath = xml_file
                    # we expect only one calculation
                    xml_parser._data = list(xml_parser.data.values())[0]
        return self._mainfile_parser

    def parse_program(self, archive: EntryArchive, index: int) -> None:
        super().parse_program(archive, index)
