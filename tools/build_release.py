"""Build two local ZIPs from a reviewed Git commit. No network operations."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import posixpath
import re
import subprocess
from tempfile import TemporaryDirectory
import tomllib
import zipfile

ROOT = Path(__file__).resolve().parents[1]


def git(*args):
    return subprocess.check_output(['git',*args],cwd=ROOT)


def snapshot():
    if git('status','--porcelain','--untracked-files=all').strip():
        raise ValueError('Review and commit changes before packaging.')
    commit=git('rev-parse','HEAD').decode('ascii').strip()
    raw=git('archive','--format=zip',commit)
    with zipfile.ZipFile(io.BytesIO(raw)) as src:
        files={item.filename:src.read(item) for item in src.infolist() if not item.is_dir()}
    return commit,files


def review(files):
    manifest=tomllib.loads(files['pyproject.toml'].decode())['tool']['kailong']['release']
    missing=set(manifest['required'])-files.keys()
    if missing:
        raise ValueError('Missing release material '+repr(sorted(missing)))
    version=re.search(r"(?m)^VERSION='([^']+)'",files['src/project.py'].decode())[1]
    for name in ('README.md','README.en.md','RELEASE_NOTES.md','CITATION.cff','docs/manual.html','docs/guide.html'):
        if version not in files[name].decode():
            raise ValueError('Check the version in '+name)
    if version!=json.loads(files['docs/synthetic-reference.json'])['version']:
        raise ValueError('Regenerate the verification results.')
    blocked={'.git','.cache','.env','output','build','dist','__pycache__','.venv','data','input','results'}
    for name,data in files.items():
        p=PurePosixPath(name)
        if (set(p.parts)&blocked or (len(p.parts)>1 and p.parts[0] not in manifest['directories'])
                or p.suffix.lower() in {'.gpx','.opju','.klproj','.lnk','.exe','.zip','.log','.pyc'}):
            raise ValueError('Unexpected archive entry '+name)
        if p.suffix.lower() in {'.gr','.cif','.fq'} and not name.startswith('example/synthetic_'):
            raise ValueError('Unexpected data file '+name)
        if p.suffix.lower() not in {'.png','.pdf','.ico'}:
            content=data.decode('utf-8-sig')
            if re.search(r'(?i)\b[A-Z]:[\\/]Users[\\/]|file:/{3}',content):
                raise ValueError('Local path in '+name)
        if name.endswith('.md'):
            for target in re.findall(r'\]\(([^)\n]+)\)',content):
                if '://' in target or target.startswith('#'):
                    continue
                target=posixpath.normpath(str(p.parent/target.split('#')[0]))
                if target not in files and not any(key.startswith(target+'/') for key in files):
                    raise ValueError(f'Broken local link in {name} to {target}')
    return f"{manifest['product']}-{version}"


def native(files,work):
    compiler=Path(os.environ['WINDIR'])/'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
    if not compiler.exists():
        raise FileNotFoundError('A .NET Framework C# compiler is required for the Windows launcher.')
    (work/'Kailong.cs').write_bytes(files['launcher/Kailong.cs'])
    (work/'kailong.ico').write_bytes(files['kailong.ico'])
    subprocess.run([str(compiler),'/nologo','/target:winexe','/platform:x64','/optimize+','/codepage:65001',
                    '/win32icon:kailong.ico','/reference:System.Windows.Forms.dll','/out:Kailong.exe',
                    'Kailong.cs'],check=True,cwd=work)
    return (work/'Kailong.exe').read_bytes()


def bundle(file,folder,files):
    with zipfile.ZipFile(file,'w',zipfile.ZIP_DEFLATED,compresslevel=8) as archive:
        for name,blob in sorted(files.items()):
            if name.endswith('.cmd'):
                blob=blob.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n')
            archive.writestr(folder+'/'+name,blob)
    with zipfile.ZipFile(file) as archive:
        if archive.testzip() or len(archive.infolist())!=len(files):
            raise ValueError('Failed archive check '+file.name)
    return hashlib.sha256(file.read_bytes()).hexdigest()+'  '+file.name


def build(dest,source_only):
    commit,files=snapshot()
    label=review(files)
    dest=(dest or ROOT/'dist'/label).resolve()
    if dest.exists():
        raise FileExistsError('Choose a new output directory.')
    dest.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=dest.parent,prefix='kailong-release-') as tmp:
        work=Path(tmp)
        out=work/'release'
        out.mkdir()
        hashes=[bundle(out/(label+'-source.zip'),'kailong-pdf',files)]
        if not source_only:
            app=dict(files)
            app['Kailong.exe']=native(files,work)
            hashes.append(bundle(out/(label+'-windows-x64.zip'),label,app))
        (out/'SHA256SUMS.txt').write_text('\n'.join(hashes)+'\n',encoding='ascii')
        (out/'manifest.json').write_text(json.dumps(dict(revision=commit,product=label,
                    source_files=sorted(files),archives=hashes),indent=2)+'\n',encoding='utf8')
        out.rename(dest)
    print('Git',commit)
    print('Output',dest)
    print(*hashes,sep='\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-only',action='store_true')
    parser.add_argument('--out',type=Path,help='New local output directory')
    args=parser.parse_args()
    build(args.out,args.source_only)
