"""Extract the publisher clinical worksheet only. No expression data are loaded."""
from audit_sources import SRC,OUT,dump
import xml.etree.ElementTree as E
import csv,re
ns={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
partial=(SRC/'HF_sharedStrings_prefix.xmlpart').read_text(encoding='utf8')
strings=[''.join(E.fromstring(x).itertext()) for x in re.findall(r'<si>.*?</si>',partial,re.S)]
rows=[]
for row in E.parse(SRC/'HF_xlsx_xl_worksheets_sheet2.xml').getroot().findall('.//m:row',ns):
 values=['']*31
 for c in row.findall('m:c',ns):
  a=''.join(x for x in c.attrib['r'] if x.isalpha());i=0
  for x in a:i=i*26+ord(x)-64
  v=c.find('m:v',ns);v=v.text if v is not None else ''
  if c.attrib.get('t')=='s':
   if int(v)>=len(strings):
    assert int(row.attrib['r'])<=2, 'Clinical data outside retrieved prefix'
    v='[Caption outside prefix; workbook sheet name independently verified]'
   else:v=strings[int(v)]
  values[i-1]=v
 rows.append(values)
with (OUT/'HF_TableS1_clinical_raw.csv').open('w',encoding='utf-8-sig',newline='') as f:csv.writer(f).writerows(rows)
for r in rows:print(r)
dump(OUT/'clinical_extraction_receipt.json',{'worksheet':'Supplementary Table 1','sheet_xml':'xl/worksheets/sheet2.xml','shared_strings_prefix_complete_elements':len(strings),'rows':len(rows),'source':'Publisher MOESM4 XLSX','scope':'Clinical header and every data cell resolved; first 2 caption strings not retrieved. Other expression worksheets not read. Sheet XML CRC verified by ZipFile; string prefix is partial and not full-member CRC verified.'})
