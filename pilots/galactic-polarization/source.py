"""Extract six ALMA IQU measurements. Only the selected rows are parsed.
Source: Goddi et al., https://arxiv.org/abs/2105.02272v1, Table 10, CC BY 4.0.
"""
import csv
import html
from pathlib import Path
import re
from urllib.request import urlopen

URL = 'https://arxiv.org/html/2105.02272v1'

def clean(text):
    text = re.sub(r'<math[^>]*alttext="([^"]+)"[^>]*>.*?</math>', r'\1', text, flags=re.S)
    return ' '.join(html.unescape(re.sub('<[^>]+>', '', text)).split())

def extract(document):
    def read(index):
        tag = f'<tr id="A5.T10.2.{index}"'
        row = document.split(tag, 1)[1].split('</tr>', 1)[0]
        return [clean(q) for q in re.findall(r'<td .*?</td>', row, re.S)]
    for day, start, label in [(6,25,24), (7,86,70)]:
        assert read(label) == [f'Apr {day}']
        assert read(start) == ['Sgr A*']
        for offset, freq in [(1,'213.1'), (2,'215.1'), (4,'229.1')]:
            row = read(start+offset)
            assert row[0] == freq
            values = [part for pair in row[1:4] for part in pair.split(r'\pm')]
            assert len(values) == 6 and all(re.fullmatch(r'-?\d+\.\d+', x) for x in values)
            yield [f'2017-04-{day:02d}', freq, *values]

if __name__ == '__main__':
    with urlopen(URL, timeout=40) as f:
        doc = f.read(2900000).decode()
    assert '2105.02272v1' in doc
    rows = list(extract(doc))
    with Path('measurements.csv').open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(['date','GHz','I_mJy','dI','Q_mJy','dQ','U_mJy','dU'])
        w.writerows(rows)
    print('Selected six Sgr A* spectral windows from Goddi et al. Table 10.')
