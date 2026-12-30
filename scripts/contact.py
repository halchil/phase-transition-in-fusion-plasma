"""PDF -> contact sheets for visual checks: contact.py in.pdf outprefix [per_sheet] [dpi]"""
import sys, pymupdf as fitz
from PIL import Image
d = fitz.open(sys.argv[1]); n = int(sys.argv[3]) if len(sys.argv) > 3 else 6; dpi = int(sys.argv[4]) if len(sys.argv) > 4 else 75
P = [Image.frombytes('RGB', (x.width, x.height), x.samples) for x in (p.get_pixmap(dpi=dpi) for p in d)]; w, h = P[0].size; c = (n+1)//2 if n > 3 else n
for i in range(0, len(P), n):
    s = Image.new('RGB', (w*c, h*(1 if n <= 3 else 2)), 'grey'); [s.paste(p, ((j%c)*w, (j//c)*h)) for j, p in enumerate(P[i:i+n])]; s.save(f'{sys.argv[2]}_{i//n+1}.png')
print(len(P))
