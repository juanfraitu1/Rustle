"""base.html with its data arrays put back from ../tables/embedded (placeholders /*TABLE embedded/NAME*/)."""
import os, re
H = os.path.dirname(os.path.abspath(__file__))
def load(): return re.sub(r'/\*TABLE ([\w./]+)\*/', lambda m: open(f'{H}/../tables/{m[1]}').read().rstrip('\n'), open(f'{H}/base.html').read())
