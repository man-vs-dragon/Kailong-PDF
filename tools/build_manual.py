"""Build the local HTML manuals using Edge and pypdf on Windows."""
import argparse
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from pypdf import PdfReader, PdfWriter
from pypdf.generic import NameObject, ArrayObject

DOCS = Path(__file__).resolve().parents[1] / 'docs'
FILES = {'manual':'Kailong-Manual-zh-CN.pdf', 'guide':'Kailong-PDF.pdf'}


def render(name, browser):
    html = DOCS / (name + '.html')
    titles = re.findall(r'<section [^>]*data-title="([^"]+)"',html.read_text(encoding='utf-8'))
    with TemporaryDirectory(prefix='kailong-print-',ignore_cleanup_errors=True) as work:
        pdf = Path(work) / 'pages.pdf'
        argv = [str(browser),'--headless','--disable-gpu','--no-first-run','--disable-extensions',
                '--disable-background-networking','--no-pdf-header-footer','--user-data-dir='+work,
                '--print-to-pdf='+str(pdf),html.as_uri()]
        subprocess.run(argv,check=True,timeout=90,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        src = PdfReader(pdf)
        if not titles or len(src.pages)!=len(titles):
            raise ValueError('Unexpected page count. Check page breaks.')
        dest = PdfWriter(clone_from=src)
        dest.page_mode='/UseOutlines'
        dest.add_metadata({'/Title':src.metadata.title,'/Author':'Kailong PDF'})
        for i,title in enumerate(titles):
            dest.add_outline_item(f'{i+1:02}  {title}',i)
            for item in dest.pages[i].get('/Annots',[]):
                link=item.get_object()
                target=str(link.get('/Dest',''))
                if re.fullmatch('/p[0-9]+',target):
                    page=dest.pages[int(target[2:])-1]
                    link[NameObject('/Dest')]=ArrayObject([page.indirect_reference,NameObject('/Fit')])
                elif 'file:' in str(link.get('/A','')):
                    raise ValueError('Local file link in PDF')
        output=DOCS/FILES[name]
        dest.write(output)
        print(output.name,len(titles),'pages')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--book',choices=tuple(FILES))
    parser.add_argument('--browser',type=Path,default=Path(os.environ.get('ProgramFiles(x86)',''))/
                        'Microsoft/Edge/Application/msedge.exe')
    args=parser.parse_args()
    for book in ([args.book] if args.book else FILES):
        render(book,args.browser)
