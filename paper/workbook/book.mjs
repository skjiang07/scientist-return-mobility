// Aggregate source workbook for the revised manuscript. Run from this folder.
import fs from 'node:fs/promises';
import {Workbook,SpreadsheetFile} from '@oai/artifact-tool';
const a=JSON.parse(await fs.readFile('data.json','utf8'));
const wb=Workbook.create(), ax=(s,v)=>s.getRange(v);
const navy='#19364A', forest='#087F73', grey='#536C7D', ice='#EFF5F7', ink='#172F3C', line='#CEDCE2', subtle='#DFEFEA';
const r={name:'Arial',color:ink,size:10},b={...r,bold:true},w={...b,color:'#FFFFFF'},z={...b,color:forest};
const col=i=>String.fromCharCode(i+65);
const count='#,##0;[Red](#,##0);0',val='0.000;-0.000;0.000',pform='0.00000',views=[],checks=[];
function sheet(name,widths,N,colour=navy,frozen=1){
 const s=wb.worksheets.add(name);s.tabColor=colour;s.showGridLines=false;
 const area=ax(s,'A1:'+col(widths.length-1)+N);
 area.format.font=r;area.format.rowHeight=20;area.format.verticalAlignment='center';area.format.wrapText=false;
 widths.forEach((wd,i)=>s.getCell(0,i).format.columnWidthPx=wd);
 if(frozen)s.freezePanes.freezeRows(frozen);
 return s;
}
function head(s,span,labels,c=navy){
 const area=ax(s,span);area.values=[labels];area.format.font=w;area.format.fill=c;area.format.rowHeight=25;
 area.format.horizontalAlignment='center';area.format.borders={insideVertical:{style:'thin',color:'#FFFFFF'}};
}
function label(s,ln,ls,rs,text,font=b,bg=ice,h=24){
 const q=ax(s,ls+ln+':'+rs+ln);if(ls!==rs)q.merge();
 ax(s,ls+ln).values=[['  '+text]];q.format.font=font;q.format.fill=bg;q.format.rowHeight=h;q.format.horizontalAlignment='left';
}
function stripe(s,n,m,last){for(let i=n+1;i<=m;i+=2)ax(s,'A'+i+':'+last+i).format.fill=ice;}
function strong(s,range){const q=ax(s,range);q.format.font=z;q.format.fill=subtle;}
function fmt(s,area,format=val){ax(s,area).setNumberFormat(format);}
function formula(s,key,f){ax(s,key).formulas=[['='+f]];}
function sig(x){return 'IF('+x+'<Guide!$F$20,"***",IF('+x+'<Guide!$D$20,"**",IF('+x+'<Guide!$B$20,"*","")))';}
function smallp(s,key,items,start=2){
 fmt(s,key+start+':'+key+(start+items.length-1),pform);
 items.forEach((p,i)=>{if(typeof p==='number'&& p<0.00001)fmt(s,key+(i+start),'0.000000000');});
}
function check(s,key,values){checks.push([s,key,values]);}
const guide=sheet('Guide',[190,118,150,116,151,126,142],84,forest,1);
const hpre=sheet('Holm tests',[74,239,118,86,93,118,125,139,100],85,forest,1);
const planned=sheet('Planned tests',[252,141,117,123,122,125,129,88],26,navy,1);
const pair=sheet('Pairs',[83,136,101,139,141,98,103,116,120,108,132,119],78,forest,2);
const flow=sheet('Flows',[91,92,92,110,110,110,110,103,109,108,108,107,117],28,forest,2);
const topic=sheet('Fit and return',[208,84,78,89,90,116,102,96,91,90,125,85],24,forest,1);
const move=sheet('Geography tests',[311,117,108,108,115,116,100,101],34,forest,1);
label(guide,1,'A','G','Former institutions and the geography of scientists’ return to 25 countries',{...w,size:15},navy,34);
label(guide,2,'A','G','Source data    /    Four main figures and eleven supplementary figures    /    Anonymous review',{...r,color:grey},ice,23);
label(guide,4,'A','G','01    Does a scientist’s own research help identify the region or the organization?    /    Fig. 4b–d',w,forest);
head(guide,'A5:G5',['Same returnees','People','Score gain','Lower 95%','Upper 95%','Raw P','Relative (%)']);
ax(guide,'A6:A7').values=[['Region'],['Organization in region']];
fmt(guide,'B6:B7',count);fmt(guide,'C6:E7');fmt(guide,'F6:F7','0.00000000');fmt(guide,'G6:G7');strong(guide,'G6:G7');
label(guide,8,'A','G','Score gain equals 1,000 times the fall in mean log loss. Relative gain divides that fall by the initial loss and multiplies by 100.',r,ice);
label(guide,9,'A','G','Fig 4, row 11 gives the paired contrast. Holm tests lists both adjustments. The P values on this guide are individual tests.',r,ice);
label(guide,11,'A','G','02    Which question does each sheet answer?',w,forest);
const features=[
 ['Planned tests','Table 1 reports all three original comparisons and the Holm adjustment. Human calibration is a separate analysis of route A.'],
 ['Pairs and Flows','Ordered pairs in 75 country and period cells, plus counts of movements between hubs and other regions in 25 countries.'],
 ['Fit and return','Topic restrictions for the same people in Fig. 3c. Separate denominators for the estimates per 100 departures in Fig. S9e.'],
 ['Geography tests','Four tests from Supplementary Table 32b and nine hub definitions from Note 23. The origin contrast has different weights from Fig. S9f.'],
 ['Fig 1 to Fig S11','Plotted quantities by panel. The final columns of Fig S9 contain flow counts and both coordinates of each country point.'],
 ['Human review / Calibration','Tables 43 to 45 and Fig. S6. Agreement on 140 cases and the calibration from the 120 candidate changes of organization.'],
 ['Further estimates','Interval estimates in Supplementary Table 27 (upper block) and Tables 29 to 42. Blank adjustment fields have no assigned family here.']];
features.forEach(([title,msg],i)=>{label(guide,i+12,'A','A',title,b,i%2?ice:'#FFFFFF',30);label(guide,i+12,'B','G',msg,r,i%2?ice:'#FFFFFF',30);ax(guide,'B'+(i+12)+':G'+(i+12)).format.wrapText=true;});
label(guide,19,'A','G','03    Reading the estimates',w,forest);
ax(guide,'A20:G20').values=[['Two-sided P below',.05,'*',.01,'**',.001,'***']];
ax(guide,'A20:G20').format.font=z;ax(guide,'A20:G20').format.horizontalAlignment='center';
const reference=[
 ['Precision','Fig 3 and Fig 4 stars use the Holm tests sheet, column G. Intervals are pointwise. Other sheets show individual tests unless marked.'],
 ['Units','pp means percentage points. A percentage of 17.8 is recorded as 17.8. Blank cells mean unavailable or inapplicable quantities.'],
 ['Denominators','People counts depend on the analysis and may overlap. No rows across figures should be added to recover the cohort.'],
 ['Paths','O shares a local institution ID. A returns locally with no shared ID. D returns to another domestic region.'],
 ['Hub status','H denotes a top-fifth region by earlier research activity. U denotes all other regions. H to H and U to U counts here always cross a region boundary.'],
 ['Uncertainty','A missing test for a descriptive share, an omission range or an assignment bound does not mean that the result was non-significant.'],
 ['Schematics','The same four hypothetical scientists appear in Fig. 1b and Supplementary Fig. 7a. Each row corresponds to one scientist and each column to one destination.'],
 ['Provenance','OpenAlex publication affiliations and separate ORCID employment histories. The accompanying files include the aggregate tables used for the plots.'],
 ['Human ratings','The initial 140 cases and the 420 additional cases are distinct. The latter provide provisional scores only. Fig. S9 uses locations.'],
 ['Recalculation','Counts on Pairs and Flows determine the geographic summary below. Statistical tests and plotted quantities are fixed estimates from the analysis scripts.']];
reference.forEach(([title,msg],i)=>{label(guide,i+21,'A','A',title,b,i%2?ice:'#FFFFFF',29);label(guide,i+21,'B','G',msg,r,i%2?ice:'#FFFFFF',29);ax(guide,'B'+(i+21)+':G'+(i+21)).format.wrapText=true;});
label(guide,32,'A','G','04    Supplementary Notes 29 to 32',w,forest);
const more29=[
 ['T46 Topic fit','Can a comparable destination still be local after excluding prior ties and requiring a comparable topic fit?'],
 ['T47 Fixed sample','How does the benchmark change among the same people? T47 Partitions compares artificial groups of the same sizes.'],
 ['T48 Decomposition','How much variation vanishes when the comparison narrows? T48 Subgroups reports coverage by domain and period.'],
 ['T49 Thresholds','What fraction of O assignments would have to change to erase the estimated gap, assuming that only non-hub O cases change?'],
 ['N30 Exchanges','T50 and T51 compare actual and random groups. A partition range is separate from a country confidence interval.'],
 ['N31 Coverage','T52 to T57 distinguish geographic matching from the availability of relevant organizations. Fig. 3f reports one pair of gaps per country.'],
 ['N32 Assessment','T58 to T60 cover 420 new cases. All answers matched after aligning cases. Earlier, separately saved versions were unavailable.'],
 ['Scope','Aggregate results only. Endpoint estimates describe uncertainty about the earlier 128 labels. Their resampling ranges are separate.']];
more29.forEach(([k,v],j)=>{label(guide,j+33,'A','A',k,b,j%2?ice:'#FFFFFF',28);label(guide,j+33,'B','G',v,r,j%2?ice:'#FFFFFF',28);ax(guide,'B'+(33+j)+':G'+(33+j)).format.wrapText=true;});
label(guide,42,'A','G','05    Individual topic information and the receiving organization',w,forest);
const extra34=[
 ['N34 Support','T61 and T62 report feasible exchanges. Fh matches topic fit and hub status. Fb also matches bands of count and size.'],
 ['N35 Peers','T63 to T65 distinguish local returns from predictions. Earlier topic coverage is compared with coverage from matched peers.'],
 ['N36 Destinations','T66 and T67 pair both levels. T68 estimates each route separately, including two more non-local cases.'],
 ['N37 Subgroups','T69 and T70 show different samples. The same people recur in the domain, baseline period and hub comparisons.'],
 ['N38 Routes','T71 to T73 track recorded return. Adjusted tests have separate rows. T72 counts departures in both cohorts together.'],
 ['Coverage','The 3,384 and 3,041 samples overlap by 1,336 people. The comparisons do not identify actual hiring opportunities.']];
extra34.forEach(([k,v],j)=>{label(guide,j+43,'A','A',k,b,j%2?ice:'#FFFFFF',28);label(guide,j+43,'B','G',v,r,j%2?ice:'#FFFFFF',28);ax(guide,'B'+(43+j)+':G'+(43+j)).format.wrapText=true;});
label(guide,50,'A','G','06    Regional redistribution in Supplementary Fig. 9',w,forest);
head(guide,'A51:G51',['Measure','People','Before (%)','After (%)','Change (pp)','Two-sided P','Holm P']);
ax(guide,'A52:A53').values=[['Share at a hub'],['Co-location']];
ax(guide,'B52:G53').formulas=[['=Flows!H28','=Flows!K28','=Flows!L28','=Flows!M28',"='Geography tests'!E7","='Geography tests'!F7"],['=Pairs!C78','=Pairs!H78','=Pairs!I78','=Pairs!J78',"='Geography tests'!E8","='Geography tests'!F8"]];
fmt(guide,'B52:B53',count);fmt(guide,'C52:E53');fmt(guide,'F52:G53',pform);strong(guide,'E52:E53');
label(guide,54,'A','G','Co-location is the probability that two different returnees in the same country and baseline period share a region.',r,ice);
label(guide,55,'A','G','These changes describe the located cohort. They do not measure the effect of international mobility on national inequality.',r,ice);

ax(guide,'A39:G39').format.rowHeight=34;
label(guide,57,'A','G','07    Return to another local institution    /    Fig. 3a,b and Supplementary Table 25',w,forest);
head(guide,'A58:G58',['Origin','People','Observed (%)','Expected (%)','Excess (pp)','Multiple','Rule']);
ax(guide,'A59:A60').values=[['Hub'],['Other region']];
ax(guide,'G59:G60').format.horizontalAlignment='center';ax(guide,'G59:G60').values=[['Identifier'],['Identifier']];
fmt(guide,'B59:B60',count);fmt(guide,'C59:F60');strong(guide,'E59:F60');
label(guide,61,'A','G','N17 Scales covers all definitions. T1 Exchange excludes former returns. These rows include them as zeros.',r,ice);
label(guide,62,'A','G','The difference in excesses and the ratio of multiples have different null values. See rows 8 and 11 of Fig 3.',r,ice);
label(guide,64,'A','G','08    Predicting the receiving group by route    /    Fig. 4e and Supplementary Table 68',w,forest);
head(guide,'A65:G65',['Sample','People','Score gain','Lower 95%','Upper 95%','Raw P','Holm within']);
ax(guide,'A66:A68').values=[['Former region'],['Another region'],['Difference in gains']];
for(const [j,k] of [18,21,24].entries()){formula(guide,'G'+(66+j),"'Fig 4'!Q"+k);}fmt(guide,'G66:G68','0.00000000');strong(guide,'G66:G68');
fmt(guide,'B66:B68',count);fmt(guide,'C66:E68');strong(guide,'C66:C68');fmt(guide,'F66:F68','0.00000000');
label(guide,69,'A','G','The final row compares the route-specific gains. See Fig 4 for later contacts and the later cohort. Fig S10 compares countries.',r,ice);
label(guide,70,'A','G','The paired difference in Fig. 4d and the non-local gain in Fig. 4e both round to 26.86. They answer different questions.',r,ice);
label(guide,72,'A','G','09    Interpreting exploratory comparisons    /    Supplementary Tables 74 and 75',w,forest);
label(guide,73,'A','G','Holm tests reports raw P, adjustment within Fig. 3 (18) or Fig. 4 (21) and adjustment across all 39 tests. Families are post hoc.',r,ice);
label(guide,74,'A','G','Figure stars refer to the within-figure adjustment. The worksheet row in column C locates each estimate on Fig 3 or Fig 4.',r,ice);
label(guide,75,'A','G','N17, N35 and N36 retain the individual tests. The planned tests on the separate sheet keep their original adjustment.',r,ice);
label(guide,76,'A','G','Fig 3, row 35 gives the signed change in the coverage gap. Subtract the gap using all organizations from the gap at equal counts.',r,ice);
label(guide,78,'A','G','10    Affiliations and regional matching    /    Supplementary Fig. 11 and Tables 76 to 80',w,forest);
label(guide,79,'A','G','Fig S11 gives each annual percentage by route and the shares of regional excess for five groups of returnees.',r,ice);
label(guide,80,'A','G','N40 Checks gives nested samples and the sequential exclusions. L is the second confirming year. B is the second host year.',r,ice);
label(guide,81,'A','G','Table 79 adds evidence of publication abroad after B and before L minus 1. Its intervals describe each estimate separately.',r,ice);
label(guide,82,'A','G','Table 80 compares route A under open and restricted exchange, then changes the denominator for the restricted exchange.',r,ice);
label(guide,83,'A','G','The aggregate values for these checks are in the observability/results folder of the review code.',r,ice);
views.push([guide,'A1:G30'],[guide,'A32:G55'],[guide,'A57:G83']);
label(planned,1,'A','H','The three comparisons in the analysis plan',{...w,size:14},navy,32);
label(planned,2,'A','H','Table 1 and Supplementary Table 5. C3 compares route A among returnees. Calibration does not change this test family.',r);
head(planned,'A4:G4',['Contrast','Identifier P','Group P','Site P','Maximum P','Holm P','Stars']);
head(planned,'A10:H10',['Contrast','Rule','People','Effect (pp)','Lower 95%','Upper 95%','Two-sided P','Stars']);
ax(planned,'A11:G19').values=a.primary.map(v=>v.slice(0,7));
fmt(planned,'C11:C19',count);fmt(planned,'D11:F19');fmt(planned,'G11:G19',pform);stripe(planned,11,19,'H');
label(planned,9,'A','H','Individual comparisons use the institutional rule in that row. C2 compares the regional and institutional timing contrasts.',b);
label(planned,21,'A','H','Holm step-down calculation for the maximum P value across the three institutional rules',b);
head(planned,'A22:E22',['Order','Maximum P','Multiplier','Product','Running max'],forest);
for(let i=0;i<3;i++){
 const y=i+5,k=i*3+11,h=i+23;
 ax(planned,'A'+y+':G'+y).formulas=[['=A'+k,'=G'+k,'=G'+(k+1),'=G'+(k+2),'=MAX(B'+y+':D'+y+')','=INDEX($E$23:$E$25,MATCH(E'+y+',$B$23:$B$25,0))','='+sig('F'+y)]];
 ax(planned,'A'+h).values=[[['First','Second','Third'][i]]];
 ax(planned,'B'+h+':E'+h).formulas=[['='+['MIN','MEDIAN','MAX'][i]+'($E$5:$E$7)','=ROWS(B'+h+':B$25)','=MIN(1,B'+h+'*C'+h+')','=MAX($D$23:D'+h+')']];
}
for(let i=11;i<=19;i++)formula(planned,'H'+i,sig('G'+i));
stripe(planned,5,7,'G');fmt(planned,'B5:F7',pform);fmt(planned,'B23:B25',pform);fmt(planned,'D23:E25',pform);
strong(planned,'F5:G7');check(planned,'A5:G7',a.adjusted);check(planned,'A11:H19',a.primary);
label(planned,26,'A','H','Aggregate inputs    main_comparisons.csv and corrected_p_values.csv. The wild cluster tests are two-sided.',r);
views.push([planned,'A1:H26']);
label(pair,1,'A','L','Co-location within country and period    /    Ordered distinct pairs    /    Aggregate rows weighted by people    /    concentration_blocks.csv',w,navy,29);
head(pair,'A2:L2',['Country','Baseline','People','Pairs before','Pairs after','Route D','Hub net','Before (%)','After (%)','Change (pp)','Weighted pre','Weighted post'],forest);
ax(pair,'A3:G77').values=a.cells;stripe(pair,3,77,'L');
ax(pair,'H3:L77').formulas=a.cells.map((row,j)=>{let i=j+3;return ['=100*D'+i+'/(C'+i+'*(C'+i+'-1))','=100*E'+i+'/(C'+i+'*(C'+i+'-1))','=I'+i+'-H'+i,'=H'+i+'*C'+i,'=I'+i+'*C'+i]});
label(pair,78,'A','B','All located returnees',w,forest);
ax(pair,'C78:J78').formulas=[[...Array.from('CDEFG').map(c=>'=SUM('+c+'3:'+c+'77)'),'=SUM(K3:K77)/C78','=SUM(L3:L77)/C78','=I78-H78']];
fmt(pair,'C3:G78',count);fmt(pair,'H3:L78');strong(pair,'J3:J77');strong(pair,'C78:J78');check(pair,'A3:G77',a.cells);check(pair,'H78:J78',[[20.46700589008,17.80009419455,-2.66691169553]]);views.push([pair,'A1:L13'],[pair,'A73:L78']);
label(flow,1,'A','M','Located returnees    /    U denotes a non-hub and H denotes a hub    /    Columns D to G count only changes of region    /    countries.csv',w,navy,29);
head(flow,'A2:M2',['Country','From U','From H','U to U','U to H','H to U','H to H','People','D','Net to H','H pre (%)','H post (%)','Change (pp)'],forest);
ax(flow,'A3:G27').values=a.flows;stripe(flow,3,27,'M');
ax(flow,'B28:G28').formulas=[Array.from('BCDEFG').map(c=>'=SUM('+c+'3:'+c+'27)')];
ax(flow,'H3:M28').formulas=Array.from({length:26},(_,j)=>{const i=j+3;return ['=B'+i+'+C'+i,'=SUM(D'+i+':G'+i+')','=E'+i+'-F'+i,'=100*C'+i+'/H'+i,'=100*(C'+i+'+J'+i+')/H'+i,'=L'+i+'-K'+i]});
label(flow,28,'A','A','Total',w,forest);fmt(flow,'B3:J28',count);fmt(flow,'K3:M28');strong(flow,'J3:J27');strong(flow,'B28:M28');check(flow,'A3:G27',a.flows);check(flow,'H28:J28',[[10595,4737,-342]]);views.push([flow,'A1:M28']);
label(topic,1,'A','L','Holding people fixed while changing the benchmark',{...w,size:14},navy,31);
label(topic,2,'A','L','Fig. 3c and Note 29    /    Each pair has the same people and excludes all recorded prior links. Variable counts people whose match status can change. Source    topic_replay.csv',r);
head(topic,'A4:L4',['Comparison','People','Cells','Local','Variable','Observed %','Expected %','Excess','Lower','Upper','Two-sided P','Stars'],forest);
const sNames=['Fields, any topic fit','Fields, similar topic fit','Supply, any topic fit','Supply, similar topic fit'];
ax(topic,'A5:K8').values=a.fit.map((v,i)=>[sNames[i],...v.slice(1)]);stripe(topic,5,8,'L');
for(let i=5;i<=8;i++){
 formula(topic,'F'+i,'100*D'+i+'/B'+i);formula(topic,'H'+i,'F'+i+'-G'+i);formula(topic,'L'+i,sig('K'+i));
}
fmt(topic,'B5:E8',count);fmt(topic,'F5:J8');fmt(topic,'K5:K8',pform);strong(topic,'H5:H8');
label(topic,10,'A','L','All columns marked Lower and Upper show a pointwise 95% interval. Excess is observed minus expected in percentage points. The last two rows change the sample.',r);
label(topic,12,'A','L','Regional outcomes per 100 departures',{...w,size:14},navy,31);
label(topic,13,'A','L','Fig. S9e    /    Includes people with no confirmed return. We enumerated 16,777,216 country sign patterns up to reversal. Source    departure_exact.csv',r);
head(topic,'A15:K15',['Measure','People','Cells','Countries','H','U','H minus U','Lower','Upper','Two-sided P','Stars'],forest);
const depNames=['Origin country','Former region','     Former institution (O)','     Other local institution (A)','Other region (D)','     D to hub','     D to non-hub','Region unresolved'];
ax(topic,'A16:J23').values=a.depart.map((v,i)=>[depNames[i],...v.slice(1)]);stripe(topic,16,23,'K');
for(let j=16;j<=23;j++){formula(topic,'G'+j,'E'+j+'-F'+j);formula(topic,'K'+j,sig('J'+j));}
fmt(topic,'B16:D23',count);fmt(topic,'E16:I23');smallp(topic,'J',a.depart.map(v=>v[9]),16);strong(topic,'G16:G23');
views.push([topic,'A1:L23']);
label(move,1,'A','H','Four exploratory comparisons in Supplementary Table 32b',{...w,size:14},navy,31);
label(move,2,'A','H','All differences are in percentage points. Stars apply to the P value in the corresponding column. Source    sensitivity_holm.csv',r);
head(move,'A4:H4',['Contrast','Estimate','Lower 95%','Upper 95%','Raw P','Holm P','Raw stars','Adj. stars'],forest);
ax(move,'A5:E8').values=a.geo.map(row=>row.slice(0,5));stripe(move,5,8,'H');fmt(move,'B5:D8');fmt(move,'E5:F8',pform);
label(move,10,'A','H','Calculation    /    Rank the raw P values, multiply by the number of tests remaining and take the running maximum.',b);
head(move,'A11:E11',['Order','Raw P','Multiplier','Product','Running max']);
for(let i=0;i<4;i++){
 let k=i+5,h=i+12;
 ax(move,'F'+k+':H'+k).formulas=[['=INDEX($E$12:$E$15,MATCH(E'+k+',$B$12:$B$15,0))','='+sig('E'+k),'='+sig('F'+k)]];
 ax(move,'A'+h).values=[['Rank '+(i+1)]];
 ax(move,'B'+h+':E'+h).formulas=[['=SMALL($E$5:$E$8,'+(i+1)+')','=ROWS(B'+h+':B$15)','=MIN(1,B'+h+'*C'+h+')','=MAX($D$12:D'+h+')']];
}
fmt(move,'B12:B15',pform);fmt(move,'D12:E15',pform);strong(move,'F5:F8');strong(move,'H5:H8');
label(move,17,'A','H','Row 5 compares non-hub origins with their eligible destinations weighted by prior field activity. Row 6 compares residuals without balancing the two groups.',r);
label(move,18,'A','H','Rows 7 and 8 concern all 10,595 people. Co-location is independent of the threshold used to identify hubs.',r);
check(move,'A5:F8',a.geo.map(v=>v.slice(0,6)));check(move,'H5:H8',a.geo.map(v=>v.slice(-1)));
label(move,20,'A','H','Sensitivity of the hub share to the classification of regions    /    Supplementary Note 23',{...w,size:13},navy,30);
label(move,21,'A','H','Each row uses the same 10,595 people. Regional ranks precede the baseline period. The share of active regions is rounded up. Source    robustness.csv',r);
head(move,'A22:H22',['Hub definition','Net count','Change (pp)','Lower 95%','Upper 95%','Raw P','Holm P','Adj. stars'],forest);
ax(move,'A23:H31').values=a.cuts;stripe(move,23,31,'H');fmt(move,'B23:B31',count);fmt(move,'C23:E31');fmt(move,'F23:G31',pform);
strong(move,'G23:H31');ax(move,'H23:H31').format.horizontalAlignment='center';
label(move,33,'A','H','The nine thresholds form a separate family. The estimate for the top fifth agrees with row 7. The two Holm values apply to different sets of tests.',r);
check(move,'A23:H31',a.cuts);views.push([move,'A1:H33']);
const study=a.audit27;
const rev=sheet('Human review',[148,91,111,97,99,105,95,105,112,111],46,forest);
const cal=sheet('Calibration',[144,105,132,94,99,97,100,88,110,106,120],64,forest);
const shade=(s,row,c,msg)=>{label(s,row,'A',c,msg,r,ice,29);ax(s,'A'+row+':'+c+row).format.wrapText=true;};
function input(s,range,values){ax(s,range).values=values;}
function block27(s,span,vals){input(s,span,vals);check(s,span,vals);}
label(rev,1,'A','J','Human review    /    Independent paired ratings    /    Supplementary Table 43',{...w,size:14},navy,34);
shade(rev,2,'J','One row per group. All A contains the two A origin groups. The two halves partition the same 140 cases. The proposed half sample is a retrospective check.');
label(rev,3,'A','J','01    Agreement after combining same and related units',w,forest);
head(rev,'A4:J4',['Cases','N','Both separate','First only','Second only','Both same','Agreements','Agree (%)','Chance (%)','Kappa']);
input(rev,'A5:F12',study.rev.map(x=>x.slice(0,6)));
for(let i=5;i<=12;i++){
 formula(rev,'G'+i,'C'+i+'+F'+i);
 formula(rev,'H'+i,'100*G'+i+'/B'+i);
 formula(rev,'I'+i,'100*((C'+i+'+D'+i+')*(C'+i+'+E'+i+')+(F'+i+'+D'+i+')*(F'+i+'+E'+i+'))/(B'+i+'*B'+i+')');
 formula(rev,'J'+i,'IF(I'+i+'=100,"NA",(H'+i+'-I'+i+')/(100-I'+i+'))');
}
fmt(rev,'B5:G12',count);fmt(rev,'H5:I12','0.00');fmt(rev,'J5:J12');stripe(rev,5,12,'J');strong(rev,'G5:J5');check(rev,'A5:J12',study.rev);
shade(rev,13,'J','First only and Second only count cases classified as separate by just that rater. Chance uses the two marginal distributions. NA means kappa is undefined.');
label(rev,15,'A','J','02    Original four responses    /    First rater in rows and second rater in columns',w,forest);
head(rev,'A16:F16',['First / second','Same','Related','Separate','Unclear','Total']);
input(rev,'A17:E20',study.cross.slice(0,4).map(x=>x.slice(0,5)));
for(let i=17;i<21;i++)formula(rev,'F'+i,'SUM(B'+i+':E'+i+')');
ax(rev,'A21').values=[['Total']];
for(let c of 'BCDEF')formula(rev,c+21,'SUM('+c+'17:'+c+'20)');
fmt(rev,'B17:F21',count);stripe(rev,17,20,'F');strong(rev,'A21:F21');check(rev,'A17:F21',study.cross);
const right27=[['Exact agreement','(B17+C18+D19+E20)/F21'],['Category agreement, separate','2*D19/(D21+F19)'],['Category agreement, same or related','2*SUM(B17:C18)/(B21+C21+F17+F18)'],['Separate, both ratings pooled','(D21+F19)/(2*F21)'],['D classified as separate by both','C10/B10']];
right27.forEach(([txt,fx],j)=>{label(rev,17+j,'G','I',txt,r,j%2?ice:'#FFFFFF',22);formula(rev,'J'+(17+j),fx);});
fmt(rev,'J17:J21','0.0%');strong(rev,'J17:J21');check(rev,'J17:J21',[[117/140],[204/224],[36/56],[224/280],[1]]);
label(rev,23,'A','J','03    Paired bootstrap uncertainty, agreement by category and the original response scale',w,forest);
head(rev,'A24:J24',['Group','Low (%)','High (%)','Kappa low','Kappa high','Separate (%)','Same (%)','Exact N','Exact (%)','Four-way κ']);
block27(rev,'A25:J28',study.ci);stripe(rev,25,28,'J');fmt(rev,'B25:G28');fmt(rev,'H25:H28',count);fmt(rev,'I25:J28');
shade(rev,29,'J','Low to high is the central 95% of 100,000 resamples within sampling groups. Separate and Same give category agreement. Exact and four-way kappa retain all four labels.');
label(rev,31,'A','J','04    Differences between each automated classification and the 240 individual human ratings of 120 A cases',w,forest);
head(rev,'A32:J32',['Procedure','Origin','Cases','Votes','Unreadable','Missed sep.','Extra sep.','Binary N','Binary (%)','3-label N']);
block27(rev,'A33:J38',study.auto);
stripe(rev,33,38,'J');fmt(rev,'C33:H38',count);fmt(rev,'I33:I38','0.00');fmt(rev,'J33:J38',count);
shade(rev,39,'J','Unreadable counts automated cases. Other disagreement columns count individual ratings. The binary outcome codes unreadable as zero. The last column keeps it as a third category.');
label(rev,41,'A','J','05    Original institution checks    /    The sample is too small to estimate missed changes separately by origin',w,forest);
head(rev,'A42:F42',['Origin','Cases','Both separate','Split','Both same','Name shared']);
block27(rev,'A43:F44',study.qa);
fmt(rev,'B43:F44',count);stripe(rev,43,44,'F');
shade(rev,46,'J','Name shared means a normalized name appeared at both stages. The printed text can differ. Human agreement cannot establish a change of employer.');
views.push([rev,'A1:J29'],[rev,'A31:J46']);
label(cal,1,'A','K','Calibration of changes in affiliation    /    Supplementary Tables 44 and 45',{...w,size:14},navy,34);
shade(cal,2,'K','Each method uses the same 60 A cases per origin group. The score is 1 when both raters select separate, 0.5 when one does and 0 otherwise. The estimates are dependent.');
label(cal,3,'A','K','01    Review of A records by automated label    /    Each set of six rows covers the same 120 reviewed cases',w,forest);
head(cal,'A4:K4',['Procedure','Origin','Label','Cases','Both sep.','Split','Both same','Score','Separate (%)','Mass (pp)','Retained (pp)']);
input(cal,'A5:G16',study.mp.map(x=>x.slice(0,7)));
input(cal,'J5:J16',study.mp.map(x=>[x[9]]));
for(let i=5;i<=16;i++){
 formula(cal,'H'+i,'E'+i+'+F'+i+'/2');
 formula(cal,'I'+i,'IF(D'+i+'=0,"NA",100*H'+i+'/D'+i+')');
 formula(cal,'K'+i,'IF(D'+i+'=0,0,J'+i+'*H'+i+'/D'+i+')');
}
stripe(cal,5,16,'K');fmt(cal,'D5:G16',count);fmt(cal,'H5:H16','0.0');fmt(cal,'I5:K16');strong(cal,'K5:K16');check(cal,'A5:K16',study.mp);
shade(cal,17,'K','Mass is the label’s contribution before multiplying by its separate fraction. The empty model stratum has weight 0.035 pp. Its point estimate is zero and the original draws allow any fraction.');
label(cal,19,'A','K','02    Planned comparison    /    Same country, period and domain    /    10,258 comparable returnees',w,forest);
head(cal,'A20:J20',['Procedure','Initial gap','Hub (%)','Other (%)','Gap (pp)','Low 95%','High 95%','Draws','Countries','Excludes 0']);
for(let i of [21,22]){
 const start=i===21?5:11;const y=study.sm[i-21];
 ax(cal,'A'+i).values=[[y[0]]];input(cal,'F'+i+':I'+i,[y.slice(5,9)]);
 formula(cal,'B'+i,'J'+(start+1)+'-J'+(start+4));
 formula(cal,'C'+i,'SUM(K'+start+':K'+(start+2)+')');
 formula(cal,'D'+i,'SUM(K'+(start+3)+':K'+(start+5)+')');
 formula(cal,'E'+i,'C'+i+'-D'+i);
 formula(cal,'J'+i,'IF(OR(F'+i+'>0,G'+i+'<0),"Yes","No")');
}
fmt(cal,'B21:G22');fmt(cal,'H21:I22',count);strong(cal,'E21:E22');check(cal,'A21:J22',study.sm);
label(cal,23,'A','B','Agreement threshold (%)');ax(cal,'C23').values=[[80]];
label(cal,23,'D','E','Expand A review?');formula(cal,'F23',`IF(AND('Human review'!H5>=C23,J21="Yes",J22="Yes"),"No","Yes")`);strong(cal,'F23');
check(cal,'F23:F23',[['No']]);
shade(cal,24,'K','Both calibrated intervals combine draws of human scores and country resampling. These are 95% simulation intervals. The expansion rule uses the original 20,000 draws and overall agreement.');
label(cal,26,'A','K','03    Sensitivity of the gap    /    Replications use the same people and 100,000 draws for each method',w,forest);
head(cal,'A27:K27',['Variant','A reviewed','Returnees','Program','Low 95%','High 95%','Model','Low 95%','High 95%','Draws','Varied']);
block27(cal,'A28:K36',study.out);
stripe(cal,28,36,'K');fmt(cal,'B28:C36',count);fmt(cal,'D28:I36');fmt(cal,'J28:J36',count);
shade(cal,37,'K','Each half includes a further ten controls. The last two rows add the log of one plus the count of other active institutions, then also the log of one plus total size. No stars apply to simulation intervals.');
label(cal,39,'A','K','04    Missed changes among O    /    Percentage of O that would need to be reclassified as A to erase the hub gap',w,forest);
head(cal,'A40:G40',['Hub O to A (%)','Hub O (%)','Other O (%)','Other, P (%)','Other, M (%)','Equal, P','Equal, M']);
input(cal,'A41:A47',study.tipping.map(z=>[z[0]]));
input(cal,'B41:C41',[study.tipping[0].slice(1,3)]);
for(let i=41;i<=47;i++){
 if(i>41){formula(cal,'B'+i,'$B$41');formula(cal,'C'+i,'$C$41');}
 for(let j=0;j<2;j++){
  formula(cal,col(3+j)+i,'(100*$E$'+(21+j)+'+A'+i+'*B'+i+')/C'+i);
  formula(cal,col(5+j)+i,'$E$'+(21+j)+'+(B'+i+'-C'+i+')*A'+i+'/100');
 }
}
fmt(cal,'A41:G47');stripe(cal,41,47,'G');strong(cal,'D41:E41');check(cal,'A41:G47',study.tipping);
shade(cal,48,'K','P denotes program and M denotes model. Other gives the non-hub percentage needed for a zero gap. Equal gives the gap in pp if the same percentage is reclassified in both groups. These are scenarios.');
label(cal,50,'A','K','05    Institutional definition, comparison weights and shared calibration uncertainty',w,forest);
head(cal,'A51:D51',['Specification','People','Program (pp)','Model (pp)']);
block27(cal,'A52:D53',study.op);fmt(cal,'B52:B53',count);fmt(cal,'C52:D53');
head(cal,'F51:I51',['Model − P','Low 95%','High 95%','Draws']);
block27(cal,'F52:I52',study.dif);fmt(cal,'F52:H52');fmt(cal,'I52:I52',count);
head(cal,'A55:C55',['Other O cases','Records','Increase (pp)']);
ax(cal,'A56:A57').values=[['Two before, one after'],['Any multiple']];block27(cal,'B56:C57',study.miss);fmt(cal,'B56:B57',count);fmt(cal,'C56:C57');
head(cal,'F55:K55',['Direct check','A score','Cases','A share (%)','Retained (%)','Gap (pp)']);
ax(cal,'F56:F57').values=[['Hub'],['Other']];
for(let i of [56,57]){
 const q=i===56?7:8;
 formula(cal,'G'+i,"'Human review'!C"+q+"+('Human review'!D"+q+"+'Human review'!E"+q+")/2");
 formula(cal,'H'+i,"'Human review'!B"+q);
 formula(cal,'I'+i,i===56?'SUM(J5:J7)':'SUM(J8:J10)');
 formula(cal,'J'+i,'G'+i+'/H'+i+'*I'+i);
}
formula(cal,'K56','J56-J57');strong(cal,'K56');fmt(cal,'I56:K57');
check(cal,'K56',[[10.46848272867884]]);
shade(cal,58,'K','Left, reassigning O records outside hubs. Right, multiplying each A share by its mean human score without automatic labels. Neither changes the recorded locations in Fig. S9.');
label(cal,60,'A','K','06    Weighted check using the sampling fractions and human ratings alone',w,forest);
head(cal,'A61:J61',['Origin','All A','Sampled A','In sample¹','Weight','A (%)','Loss sum','Loss (pp)','Revised (%)','Gap (pp)']);
input(cal,'A62:B63',study.survey.map(v=>v.slice(0,2)));
input(cal,'D62:E63',study.survey.map(v=>v.slice(3,5)));
input(cal,'G62:G63',study.survey.map(v=>[v[6]]));
for(let i of [62,63]){
 formula(cal,'C'+i,'H'+(i-6));formula(cal,'F'+i,'I'+(i-6));
 formula(cal,'H'+i,'100*G'+i+'*B'+i+'/C'+i+'/E'+i);
 formula(cal,'I'+i,'F'+i+'-H'+i);
}
formula(cal,'J62','I62-I63');stripe(cal,62,63,'J');fmt(cal,'B62:E63',count);fmt(cal,'F62:J63');strong(cal,'J62');
check(cal,'A62:I63',study.survey);check(cal,'J62',[[study.survey[0][8]-study.survey[1][8]]]);
shade(cal,64,'K','¹ Reviewed A cases with positive comparison weight. Weight is the total for all comparable returnees in each group. Loss sum adds each sampled weight multiplied by one minus the mean rating for separate organizations.');
ax(cal,'A64:K64').format.rowHeight=39;
for (const area of ['I13','I16','J21:J22','K28:K36','F23']) ax(cal,area).format.horizontalAlignment='center';
ax(rev,'J10').format.horizontalAlignment='center';
ax(cal,'A48:K48').format.rowHeight=37;
views.push([cal,'A1:K24'],[cal,'A26:K48'],[cal,'A50:K64']);
for(const [name,rows] of Object.entries({...a.figs,...a.notes31})){
 const widths=[74,253,264,142,91,104,103,103,104,274,306,360,65,128,66,294].concat(name==='Fig S9'?[105,100,100]:name==='Fig S6'?[155]:name==='Fig 3'?[105]:[]);
 if(['Fig 3','Fig 4','Fig S10','Fig S11','N40 Checks','N17 Scales','T1 Exchange'].includes(name)||/^N3[4-8]/.test(name)){widths[1]=263;widths[2]=286;widths[3]=252;widths[8]=178;widths[11]=406;}
 if(name==='Fig 3'||name==='Fig 4'){widths[14]=105;widths.push(126,143);}
 const end=col(widths.length-1),N=rows.length,colour=(name.includes('S')||name.startsWith('N3'))?forest:navy;
 const s=sheet(name,widths,N,colour);
 ax(s,'A2:'+end+N).values=rows.slice(1);head(s,'A1:'+end+1,rows[0],colour);
 stripe(s,2,N,end);
 ax(s,'A2:A'+N).format.font={...b,color:colour};ax(s,'F2:F'+N).format.font=b;ax(s,'O2:O'+N).format.font=z;ax(s,'O2:O'+N).format.horizontalAlignment='center';
 fmt(s,'F2:H'+N);fmt(s,'E2:E'+N,count);smallp(s,'N',rows.slice(1).map(v=>v[13]));ax(s,'K2:L'+N).format.font={...r,color:grey};
 if(name==='Fig S9'){fmt(s,'Q2:Q'+N,count);fmt(s,'R2:S'+N);ax(s,'L2:L'+N).format.wrapText=true;}
 if(name==='Fig S6'){fmt(s,'Q2:Q'+N);fmt(s,'F2:F16',count);}
 if(name==='Fig 3')fmt(s,'Q2:Q'+N,count);
 for(let j=1;j<rows.length;j++){
  let i=j+1,row=rows[j];
  if((row[8]==='people'||row[8]==='cases')&&Number.isInteger(row[5]))fmt(s,'F'+i,count);
  if(name.startsWith('N3')||['Fig 2','Fig 3','Fig 4','Fig S10','Fig S11','N40 Checks','N17 Scales','T1 Exchange','Fig S7','Fig S8','Fig S9'].includes(name)){
   for(const [id,limit]of [[1,31],[2,34],[3,16],[8,11],[9,34],[10,37],[11,42],[15,38]]){
    if((row[id]||'').length>limit){ax(s,col(id)+i).format.wrapText=true;ax(s,'A'+i+':'+end+i).format.rowHeight=37;}
   }
  }
  if(j>1&&row[0]!==rows[j-1][0])ax(s,'A'+i+':'+end+i).format.borders={top:{style:'thin',color:line}};
  if((row[11]||'').length>42)ax(s,'A'+i+':'+end+i).format.rowHeight=36;
  if(['Fig 3','Fig 4','Fig S10','Fig S11','N40 Checks','N17 Scales','T1 Exchange'].includes(name)||/^N3[4-8]/.test(name)){
   const lines=Math.max(...[1,2,3,8,9,10,11,15].map(k=>Math.ceil((row[k]||'').length/(widths[k]/8.4))));
   ax(s,'A'+i+':'+end+i).format.rowHeight=Math.max(22,lines*15+7);
   ax(s,'B'+i+':D'+i).format.wrapText=true;ax(s,'I'+i+':L'+i).format.wrapText=true;
   if(typeof row[13]==='number'&&row[13]<.0001)fmt(s,'N'+i,row[13]<1.e-6?'0.000E+00':'0.00000000');
   if(!['Fig 3','Fig 4'].includes(name)&&typeof row[13]==='number'){formula(s,'O'+i,sig('N'+i));ax(s,'O'+i).format.font=z;}
  }
 }
 check(s,'A1:'+end+N,rows);views.push([s,'A1:'+end+Math.min(11,N)]);
 if(name==='Fig 3')views.push([s,'A11:S28'],[s,'A29:S41']);
 if(name==='Fig S11')views.push([s,'A81:P87']);
 if(name==='N40 Checks')views.push([s,'A28:P46']);
 if(name==='Fig S7')views.push([s,'A18:P29']);
 if(name==='Fig S8')views.push([s,'A16:P23']);
 if(name.startsWith('N3'))views.push([s,'A'+Math.max(2,N-12)+':P'+N]);
 if(name==='Fig 4')views.push([s,'A9:R17'],[s,'A18:R24']);
 if(name==='N17 Scales')views.push([s,'A12:P31']);
 if(name==='Fig S9')views.push([s,'A24:S42']);
 if(name==='Fig S6')views.push([s,'A12:Q27']);
}
const n=a.supp.length+1;
const add=sheet('Further estimates',[76,295,109,97,97,111,136,72,119,77,255,456,72],n,grey);
head(add,'A1:M1',['Table','Contrast key','Estimate','Lower','Upper','Unit','Two-sided P','Stars','Holm P','Adj.','Source','Selection and direction','Set'],grey);
ax(add,'A2:M'+n).values=a.supp;stripe(add,2,n,'M');fmt(add,'C2:E'+n,'0.0000;-0.0000;0.0000');smallp(add,'G',a.supp.map(v=>v[6]));fmt(add,'I2:I'+n,pform);
ax(add,'A2:A'+n).format.font=b;ax(add,'C2:C'+n).format.font=b;ax(add,'B2:B'+n).format.wrapText=true;ax(add,'L2:L'+n).format.wrapText=true;
ax(add,'H2:H'+n).format.font=z;ax(add,'J2:J'+n).format.font=z;
for(let j=0;j<a.supp.length;j++){
 const row=a.supp[j],i=j+2;
 if(row[1].length>36||row[11].length>55)ax(add,'A'+i+':M'+i).format.rowHeight=35;
 if(j>0&&row[0]!==a.supp[j-1][0])ax(add,'A'+i+':M'+i).format.borders={top:{style:'thin',color:line}};
}
check(add,'A2:M'+n,a.supp);views.push([add,'A1:M12'],[add,'A60:M69']);
for(const [tab,range] of [[move,'G5:H8'],[planned,'G5:G7'],[planned,'H11:H19'],[topic,'L5:L8'],[topic,'K16:K23'],[add,'H2:H'+n],[add,'J2:J'+n]]){
 const v=ax(tab,range);v.format.horizontalAlignment='center';v.format.font={...z,size:11};
}
for(const [nm,d] of Object.entries(a.extra)){
 const end=col(d.widths.length-1),N=d.rows.length+3;
 const tab=sheet(nm,d.widths,N+5,forest,3);
 label(tab,1,'A',end,d.title,{...w,size:14},navy,33);
 label(tab,2,'A',end,'Supplementary Note 29    /    Exploratory analysis    /    Initial review and earlier diagnostics',r,ice,23);
 head(tab,'A3:'+end+3,d.header,forest);
 const v='A4:'+end+N;block27(tab,v,d.rows);check(tab,'A3:'+end+3,[d.header]);
 stripe(tab,4,N,end);ax(tab,v).format.rowHeight=23;
 for(const c of d.integer)fmt(tab,c+'4:'+c+N,count);
 for(const c of d.dec)fmt(tab,c+'4:'+c+N,'0.0000;-0.0000;0.0000');
 if(d.prob)smallp(tab,d.prob,d.rows.map(x=>x[d.prob.charCodeAt(0)-65]),4);
 if(d.star){const rt=ax(tab,d.star+'4:'+d.star+N);rt.format.horizontalAlignment='center';rt.format.font=z;}
 for(const c of d.bold)ax(tab,c+'4:'+c+N).format.font=z;
 ax(tab,'A4:A'+N).format.font=b;
 d.rows.forEach((row,j)=>{
  const i=j+4;
  if(j>0&&row[0]!==d.rows[j-1][0]&&!nm.startsWith('T46')&&!nm.includes('Partitions'))ax(tab,'A'+i+':'+end+i).format.borders={top:{style:'thin',color:line}};
  if(nm==='T48 Decomposition'&&row[1]==='All')strong(tab,'A'+i+':'+end+i);
 });
 label(tab,N+2,'A',end,'Reading these estimates',w,forest,22);
 d.notes.forEach((txt,j)=>{const i=N+3+j;label(tab,i,'A',end,txt,r,j%2?ice:'#FFFFFF',33);ax(tab,'A'+i+':'+end+i).format.wrapText=true;});
 views.push([tab,'A1:'+end+(N+5)]);
}
for(const j of [0,1]){
 const q=['E','F','G','H','N','F'].map((c,i)=>"='Fig 4'!"+c+((i===5?9:7)+j));
 ax(guide,'B'+(6+j)+':G'+(6+j)).formulas=[q];
}
for (const j of [0,1]){
 const a=2+3*j;
 ax(guide,'B'+(59+j)+':F'+(59+j)).formulas=[[['E',a],['F',a],['F',a+1],['F',a+2],['F',9+j]].map(([c,k])=>"='Fig 3'!"+c+k)];
}
for(const [j,k] of [18,21,24].entries())ax(guide,'B'+(66+j)+':F'+(66+j)).formulas=[['E','F','G','H','N'].map(c=>"='Fig 4'!"+c+k)];
// Add a transparent step-down calculation to the unrounded displayed tests.
const hsheet=wb.worksheets.getItem('Holm tests');
const hrows=a.holm.slice(1);
head(hsheet,'A1:I1',a.holm[0],forest);
stripe(hsheet,2,40,'I');
ax(hsheet,'A2:C40').values=hrows.map(t=>t.slice(0,3));
const pformat=(s,c,p)=>fmt(s,c,p<0.0001?'0.0000E+00':'0.00000');
const lookup=(v,from,to,sorted,values)=>'INDEX($'+values+'$'+from+':$'+values+'$'+to+',MATCH('+v+',$'+sorted+'$'+from+':$'+sorted+'$'+to+',0))';
const noteRows=[
  'Read G for the reported tests in Figures 3 and 4. H combines all 39 tests. Stars use G. The 95% intervals are pointwise.',
  'C gives the figure row. In 3e, equal minus all is paired. In 4c, only the difference between relative gains has its own test.',
  'Below, the two left blocks order the tests within each family. The block at right orders all 39 tests together.',
  'For each rank, multiply the ordered P by the number of tests remaining. Take the running maximum, capped at one.'
];
noteRows.forEach((msg,j)=>label(hsheet,41+j,'A','I',msg,j===0?w:r,j===0?forest:ice,23));
head(hsheet,'A46:I46',['Family','Rank within','Remaining','Ordered P','Holm within','Rank of 39','Remaining','Ordered P','Holm across 39']);
stripe(hsheet,47,85,'I');
const sorted=hrows.map(t=>t[5]).sort((x,y)=>x-y);
const sortedH=hrows.map(t=>t[7]).sort((x,y)=>x-y);
const isorted=[...hrows.slice(0,18).sort((x,y)=>x[5]-y[5]),...hrows.slice(18).sort((x,y)=>x[5]-y[5])];
const helper=[];
for(const [j,t] of hrows.entries()){
 const i=2+j,k=47+j, f=t[0][0],sheetname='Fig '+f;
 const from=f==='3'?47:65,to=f==='3'?64:85,lo=from-45,hi=to-45;
 const ref=wb.worksheets.getItem(sheetname);
 const col1=f==='3'?'R':'Q',col2=f==='3'?'S':'R';
 ax(hsheet,'A'+k).values=[['Fig '+f]];
 for(const [cc,rr] of [['D','E'],['E','F'],['F','N']])formula(hsheet,cc+i,"'"+sheetname+"'!"+rr+t[2]);
 // formula() prefixes "=".
 formula(hsheet,'B'+k,'ROW()-'+(from-1));formula(hsheet,'C'+k,(to-from+2)+'-B'+k);
 formula(hsheet,'D'+k,'SMALL($F$'+lo+':$F$'+hi+',B'+k+')');
 formula(hsheet,'E'+k,'MIN(1,MAX('+(k===from?'0':'E'+(k-1))+',D'+k+'*C'+k+'))');
 formula(hsheet,'F'+k,'ROW()-46');formula(hsheet,'G'+k,'40-F'+k);
 formula(hsheet,'H'+k,'SMALL($F$2:$F$40,F'+k+')');
 formula(hsheet,'I'+k,'MIN(1,MAX('+(k===47?'0':'I'+(k-1))+',G'+k+'*H'+k+'))');
 formula(hsheet,'G'+i,lookup('F'+i,from,to,'D','E'));
 formula(hsheet,'H'+i,lookup('F'+i,47,85,'H','I'));
 formula(hsheet,'I'+i,sig('G'+i));
 formula(ref,col1+t[2],"'Holm tests'!G"+i);
 formula(ref,col2+t[2],"'Holm tests'!H"+i);
 formula(ref,'O'+t[2],sig(col1+t[2]));
 pformat(ref,col1+t[2],t[6]);pformat(ref,col2+t[2],t[7]);
 for (const [ch,pos] of [['F',5],['G',6],['H',7]])pformat(hsheet,ch+i,t[pos]);
 for (const [ch,pp] of [['D',isorted[j][5]],['E',isorted[j][6]],['H',sorted[j]],['I',sortedH[j]]])pformat(hsheet,ch+k,pp);
 helper.push(['Fig '+f,k-from+1,to-k+1,isorted[j][5],isorted[j][6],j+1,39-j,sorted[j],sortedH[j]]);
}
fmt(hsheet,'D2:D40',count);fmt(hsheet,'E2:E40','0.00;-0.00;0.00');
strong(hsheet,'G2:G40');ax(hsheet,'I2:I40').format.font=z;
ax(hsheet,'I2:I40').format.horizontalAlignment='center';
ax(hsheet,'A20:I20').format.borders={top:{style:'medium',color:navy}};
check(hsheet,'A1:I40',a.holm);check(hsheet,'A47:I85',helper);
views.push([hsheet,'A1:I19'],[hsheet,'A20:I44'],[hsheet,'A46:I65'],[hsheet,'A66:I85']);

wb.recalculate();
for(const [s,key,want] of checks){
 let got=ax(s,key).values;
 for(let i=0;i<want.length;i++)for(let j=0;j<want[i].length;j++){
  const x=got[i][j],y=want[i][j];
  if(typeof y==='number'&&typeof x==='number'?Math.abs(x-y)<2e-9:(x??'')===(y??''))continue;
  throw Error([s.name,key,i,j,x,y].join(' / '));
 }
}
const inspect=await wb.inspect({kind:'region',sheetId:'Guide',range:'A5:G7',maxChars:600,tableMaxRows:3,tableMaxCols:7});
const err=await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!|#SPILL!|#CALC!',options:{useRegex:true,maxResults:3},maxChars:380});
console.log(inspect.ndjson.slice(0,570),err.ndjson.slice(0,330));
await fs.mkdir('views',{recursive:true});
for(const [i,[s,target]] of views.entries()){
 if(process.env.FAST_REVIEW && !['Guide','Holm tests','Fig 3','Fig 4','Fig S11','N40 Checks'].includes(s.name))continue;
 const png=await wb.render({sheetName:s.name,range:target,format:'png',scale:1});
 await fs.writeFile('views/'+String(i+1).padStart(2,'0')+'_'+s.name+'.png',new Uint8Array(await png.arrayBuffer()));
}
const file=await SpreadsheetFile.exportXlsx(wb);
await file.save('Source_Data.xlsx');
console.log('Verified '+checks.length+' data ranges and rendered '+views.length+' previews.');
