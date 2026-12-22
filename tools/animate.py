# Joins PNG frames into an animated WebP that loops.
#   python3 tools/animate.py <out.webp> <frame.png> ...
import sys
from PIL import Image

frames = [Image.open(f).convert('RGB') for f in sys.argv[2:]]
for frame in frames:
    frame.thumbnail((760, 760))
frames[0].save(sys.argv[1], 'WEBP', save_all=True, append_images=frames[1:], duration=70, loop=0,
               quality=72, method=6)
