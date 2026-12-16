"""Contact sheet: each picture in normal vision, protanopia, deuteranopia, tritanopia (Machado 2009).
Usage: cvd_sheet.py out.png label1=img1.png label2=img2.png ..."""
import sys
import numpy as np
from PIL import Image, ImageDraw
M = {"protanopia": [[0.152286,1.052583,-0.204868],[0.114503,0.786281,0.099216],[-0.003882,-0.048116,1.051998]],
     "deuteranopia": [[0.367322,0.860646,-0.227968],[0.280085,0.672501,0.047413],[-0.011820,0.042940,0.968881]],
     "tritanopia": [[1.255528,-0.076749,-0.178779],[-0.078411,0.930809,0.147602],[0.004733,0.691367,0.303900]]}
lin = lambda c: np.where(c <= 0.04045, c/12.92, ((c+0.055)/1.055)**2.4)
srgb = lambda c: np.where(c <= 0.0031308, 12.92*c, 1.055*np.clip(c,0,1)**(1/2.4)-0.055)
def sim(img, kind):
    a = np.asarray(img, float)[..., :3] / 255
    if kind != "normal":
        a = srgb(np.clip(lin(a) @ np.array(M[kind]).T, 0, 1))
    return Image.fromarray((a*255+0.5).astype(np.uint8))
side = 360
rows = [a.split("=", 1) for a in sys.argv[2:]]
kinds = ["normal", "protanopia", "deuteranopia", "tritanopia"]
sheet = Image.new("RGB", (160 + side*4, 30 + side*len(rows)), "white")
d = ImageDraw.Draw(sheet)
for j, k in enumerate(kinds):
    d.text((160 + j*side + 10, 8), k, fill="black")
for i, (label, path) in enumerate(rows):
    img = Image.open(path).convert("RGB").resize((side, side), Image.LANCZOS)
    d.text((8, 30 + i*side + side//2), label, fill="black")
    for j, k in enumerate(kinds):
        sheet.paste(sim(img, k), (160 + j*side, 30 + i*side))
sheet.save(sys.argv[1])
