"""Recheck all 20 source map counts against published workbooks.
Requires requests, Pillow, pandas and openpyxl. No weights or raw slides required.
The files downloaded by inputs() are saved in the local cache.
"""
from run20 import inputs,mapped,C,zipfile,pd
from overlap import table
from pathlib import Path
from math import isclose

if __name__=='__main__':
    if not __debug__:raise SystemExit('Use Python with assertions enabled.')
    rows=table(Path(__file__).resolve().parent/'results/map_counts.csv')
    items=inputs()
    assert len(rows)==len(items)==20
    m=pd.read_excel(C/'tcga_metadata.xlsx').set_index('caseid')
    assert m.index.is_unique
    with zipfile.ZipFile(C/'maps.zip') as z:
        for i,(item,record) in enumerate(zip(items,rows),1):
            estimate=mapped(i,item,m,z)
            assert estimate.keys()==record.keys()
            assert record['code']==estimate['code']
            for key in record:
                if key!='code':
                    assert isclose(float(record[key]),estimate[key],rel_tol=1e-12,abs_tol=1e-11)
    print('PASS. All 20 maps, workbook counts, source densities and proportions verified from source inputs.')
