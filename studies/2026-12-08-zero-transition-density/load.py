"""Load one TD log as quchemreport does (scanlog.process_logfile_list), for the zero transition
density investigation (O2 T3, 08/12/2026). Run from the repository root."""
import contextlib, io, os, sys, tempfile
import yaml
sys.path.insert(0, os.getcwd())
from quchemreport.config.config import Config
from quchemreport.parser_engine.scanlog import process_logfile_list
from tests.datafiles import log

def load(path, solver):
    with open("example.yaml") as fd:
        cfg = yaml.safe_load(fd)
    cfg["logfiles"] = [dict(path=log(path), type="td", reference=True)]
    cfg["program"] = solver
    config = Config(**cfg)
    tmp = tempfile.mkdtemp()
    with contextlib.redirect_stdout(io.StringIO()):
        _, models = process_logfile_list(config, log_storage_path=tmp)
    return models[0]
