import sharp from 'sharp';
import fs from 'node:fs/promises';
const root='C:/Users/CYZ20/Documents/单细胞测序/reports/导师汇报_20261021_v1/制作_20261021';
await fs.mkdir(root+'/contact_final',{recursive:true});
for(let start=1;start<=45;start+=4){const layers=[];for(let j=0;j<4&&start+j<=45;j++){const data=await sharp(root+'/powerpoint_render_final/slide_'+String(start+j).padStart(2,'0')+'.png').resize(1000,563).png().toBuffer();layers.push({input:data,left:(j%2)*1000,top:Math.floor(j/2)*563});}await sharp({create:{width:2000,height:1126,channels:3,background:'#dddddd'}}).composite(layers).png().toFile(root+'/contact_final/sheet_'+start+'.png');}
