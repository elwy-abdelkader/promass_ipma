import re, base64, pathlib

order = ['promass_data.js', 'core.js', 'rawreader.js', 'msxml.js', 'chem.js', 'seqengine.js', 'analysis.js']
core = '\n'.join(re.sub(r"if \(typeof module !== 'undefined'\)[^\n]*\n?", "", open(f).read()) for f in order)
t = open('template.html').read().replace('/*CORE*/', core)
A = pathlib.Path('../assets')
fonts_css = open('fonts.css').read()

# hosted build: fonts and the drawer are files on this site, so no third-party request is made
open('../index.html', 'w').write(t.replace('/*FONTS*/', fonts_css.replace('FONT:', 'assets/fonts/')))

# offline build: one file that needs no network at all
b64 = lambda p, m: f'data:{m};base64,' + base64.b64encode((A / p).read_bytes()).decode()
off = t.replace('/*FONTS*/', re.sub(r'FONT:(\S+?\.woff2)', lambda m: b64('fonts/' + m.group(1), 'font/woff2'), fonts_css))
off = off.replace('<script src="assets/smiles-drawer.min.js" defer></script><!--SMILESDRAWER-->',
                  '<script>\n' + (A / 'smiles-drawer.min.js').read_text() + '\n</script>')
off = off.replace('<title>', '<!-- Offline build: every asset is inlined, so this single file runs with no network. -->\n<title>', 1)
open('../promass_ipma_offline.html', 'w').write(off)

h, o = pathlib.Path('../index.html').stat().st_size, pathlib.Path('../promass_ipma_offline.html').stat().st_size
print(f'index.html {h/1024:.0f} KB (+ assets {sum(f.stat().st_size for f in A.rglob("*") if f.is_file())/1024:.0f} KB) · offline {o/1024:.0f} KB')
