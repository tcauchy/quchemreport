# Starts coverage in every Python process when COVERAGE_PROCESS_START is set (report runs started
# by the slow tests in a subprocess, MEP worker processes).
import coverage
coverage.process_startup()
