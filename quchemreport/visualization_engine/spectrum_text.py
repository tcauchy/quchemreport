"""Text files of the spectra (columns: wavenumber in cm-1, wavelength in nm, epsilon and, for the
CD and CPL spectra, Delta epsilon in L mol-1 cm-1 in the gauge of the picture, then in the other gauge),
written next to the pictures. For the emission and CPL spectra epsilon is the molar coefficient of stimulated emission
(spectrum_plots.plot_emission).
"""

from quchemreport.utility_services import units

def textfile_absorption(xvalues, spectrum, file_name=None):
    """Write ``<file_name>UV-Abso-Spectrum.txt``: absorption spectrum (epsilon)."""
    outputfile=open("{}UV-Abso-Spectrum.txt".format(file_name),"w")
    outputfile.write(" cm-1    nm    Epsilon (L.mol-1.cm-1)    \n")
    x_index = 0 
    for x in xvalues:
        outputfile.write("%d    %.1f         %d \n" %(x, units.wnb2nm(x), spectrum[0,x_index]))
        x_index += 1
    outputfile.write("\n")
    outputfile.close()                                                 


def _signed_columns(outputfile, xvalues, spectrum, CDspectrum, CDother, gauge, emission=False):
    """Rows of a CD or CPL text file: cm-1, nm, epsilon, Delta epsilon of the spectrum (gauge of the picture) and
    Delta epsilon of the other gauge (nan when the log does not give it). The last column is always written, so
    that the format does not depend on the log and the user can plot both curves (audit finding F-SCI-3,
    Thomas Cauchy 15/12/2026; four columns until then). emission: names of the columns, and epsilon with two decimals
    (textfile_emission)."""
    epsilon, digits = ("Epsilon_em", 2) if emission else ("Epsilon", None)
    other = {"velocity": "length", "length": "velocity"}.get(gauge, "other gauge")
    outputfile.write(f" cm-1    nm    {epsilon} (L.mol-1.cm-1)  Delta-{epsilon} (L.mol-1.cm-1, R({gauge}))  "
                     f"Delta-{epsilon} (L.mol-1.cm-1, R({other}))\n")
    for x_index, x in enumerate(xvalues):
        last = "%.2f" % CDother[0, x_index] if CDother is not None else "nan"
        value = "%d" % spectrum[0, x_index] if digits is None else "%.*f" % (digits, spectrum[0, x_index])
        outputfile.write("%d    %.1f         %s               %.2f               %s\n"
                         % (x, units.wnb2nm(x), value, CDspectrum[0, x_index], last))
    outputfile.write("\n")


def textfile_absorption_and_CD(xvalues, spectrum, CDspectrum, file_name=None, CDother=None, gauge=None):
    """Write ``<file_name>UV-Abso-CD-Spectrum.txt``: absorption and CD spectra, and the CD of the other gauge."""
    with open("{}UV-Abso-CD-Spectrum.txt".format(file_name), "w") as outputfile:
        _signed_columns(outputfile, xvalues, spectrum, CDspectrum, CDother, gauge)


def textfile_emission(xvalues, spectrum, file_name=None):
    """Write ``<file_name>UV-Emi-Spectrum.txt``: emission spectrum. Two decimals (17/12/2026, Thomas Cauchy): written as
    integers until then, the emission of acetone S1 (f = 0.0007, maximum 51) lost its shape."""
    with open("{}UV-Emi-Spectrum.txt".format(file_name), "w") as outputfile:
        outputfile.write(" cm-1    nm    Epsilon_em (L.mol-1.cm-1)    \n")
        for x, value in zip(xvalues, spectrum[0]):
            outputfile.write("%d    %.1f         %.2f \n" % (x, units.wnb2nm(x), value))
        outputfile.write("\n")


def textfile_emission_and_CPL(xvalues, spectrum, CDspectrum, file_name=None, CDother=None, gauge=None):
    """Write ``<file_name>UV-Abso-CD-Emi-Spectrum.txt``: emission and CPL spectra, and the CPL of the other gauge."""
    with open("{}UV-Abso-CD-Emi-Spectrum.txt".format(file_name), "w") as outputfile:
        _signed_columns(outputfile, xvalues, spectrum, CDspectrum, CDother, gauge, emission=True)
