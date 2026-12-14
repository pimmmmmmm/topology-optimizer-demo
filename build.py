"""Rebuild index.html from src/. Usage: python3 build.py"""
from pathlib import Path
src = Path(__file__).parent / 'src'
page = (src / 'page.tpl.html').read_text()
for marker, name in [('/*__THREE__*/', 'three.min.js'), ('/*__CORE__*/', 'core.js'), ('/*__CORE3D__*/', 'core3d.js')]:
    assert page.count(marker) == 1, marker
    page = page.replace(marker, (src / name).read_text())
(Path(__file__).parent / 'index.html').write_text(page)
print('index.html written,', len(page), 'bytes')
