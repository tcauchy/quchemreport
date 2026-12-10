"""Manifest of the pictures of a report: every picture file the pictures stage wrote, the iso-value of
each iso-surface picture, and the iso-value rules of the captions.

Why (audit point E1, commit 4/5, approved by Thomas Cauchy on 10/12/2026,
validation/audits_20261206/point_E1/PLAN.md section 10): the report decided whether to show a picture,
and its second point of view (_cam2), by testing the file on disk, at 25 places. A picture that
failed to be written disappeared without a word, a stray picture left in the folder could be shown,
and a report could not be rebuilt from the computed data without scanning the folder (audit point E3).
The pictures stage now records every file it writes (visualization_engine.written) and the report
asks this manifest; once, at the end of the pictures stage, every recorded file is checked on disk.
Before 10/12/2026 the iso-values travelled alone, as data_enrichment.isovalues.PictureIsovalues
(rules, pictures).
"""
import os
from dataclasses import dataclass, field

from quchemreport.utility_services.naming import second_view


@dataclass(frozen=True)
class PictureManifest:
    """Pictures of one report.

    rules : dict
        kind -> settings.IsovalueRule (ImageSettings.isovalues), for the captions.
    files : frozenset
        File names (without folder) of every picture written, each point of view included.
    isovalues : dict
        File name of each iso-surface picture -> its Isovalue (utility_services.computed_data), computed
        in data_enrichment (isovalues.picture_isovalues, nto_isovalues).
    """
    rules: dict
    files: frozenset = frozenset()
    isovalues: dict = field(default_factory=dict)

    def drawn(self, name: str) -> bool:
        """The picture name (a file name, folder ignored) was written."""
        return os.path.basename(name) in self.files

    def views(self, name: str) -> list:
        """The points of view written of the picture name: [name, its second view] or [name]; [] when
        the picture was not written."""
        name = os.path.basename(name)
        if name not in self.files:
            return []
        return [name] + ([second_view(name)] if second_view(name) in self.files else [])
