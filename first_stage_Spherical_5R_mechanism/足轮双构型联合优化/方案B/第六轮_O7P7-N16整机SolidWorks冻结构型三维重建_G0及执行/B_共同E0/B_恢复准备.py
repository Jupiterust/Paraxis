from pathlib import Path
w=Path.cwd()
pid=(w/'B_当前PID.txt').read_text().strip()
def read(name):return (w/name).read_text('utf-8-sig')
def put(name,text):(w/name).write_text(text,'utf8')
rows={}
for n in ['B_实例.tsv','B_补入实例.tsv']:
 for x in read(n).splitlines():rows[x.split('\t')[0]]=x
put('B_实施实例.tsv','\n'.join(rows.values()))
cs=read('B_native.cs').replace('40312',pid)
cs=cs.replace('list);\n var d=New','list);\n var d=New')
a=cs.index('string cur=null;');b=cs.index('var d=New("Assembly.ASMDOT")',a)
cs=cs[:a]+cs[a:b].replace('B_简化几何.tsv','B_补入外形.tsv')+cs[b:]
cs=cs.replace('B_实例.tsv','B_实施实例.tsv')
a=cs.index('if(!used.Contains(path))');b=cs.index('all[key]=',a)
cs=cs[:a]+'''var T=r.Skip(2).Take(16).Select(N).ToArray();
 var placed=Arr(K(key+".addcomponents3",()=>a.AddComponents3(new[]{path},T,new[]{""})));
 Need(placed.Length==1,"direct insert "+key+" returned "+placed.Length);var c=(IComponent2)placed[0];
 var measured=(double[])c.Transform2.ArrayData;
 if(T.Zip(measured,(x,y)=>Math.Abs(x-y)).Max()>1e-8){
 d.ClearSelection2(true);if(c.IsFixed()){Need(c.Select4(false,null,false),"select");K(key+".unfix",()=>{a.UnfixComponent();return 1;});}
 K(key+".position",()=>{c.Transform2=(MathTransform)mu.CreateTransform(T);return 1;});}
 if(!c.IsFixed()){d.ClearSelection2(true);Need(c.Select4(false,null,false),"select fix "+key);K(key+".fix",()=>{a.FixComponent();return 1;});}
 d.ClearSelection2(true);measured=(double[])c.Transform2.ArrayData;Need(T.Zip(measured,(x,y)=>Math.Abs(x-y)).Max()<1e-8,"native pose "+key);
 if((all.Count+1)%8==0){Save(d,outfile);File.WriteAllText(Path.Combine(wd,"B_在制实例索引.json"),ser.Serialize(book));}
 '''+cs[b:]
cs=cs.replace('var used=new HashSet<string>();int activateErr=0;','').replace('int er=0,wr=0;','')
cs=cs.replace('var d=New("Assembly.ASMDOT");','sw.DocumentVisible(false,1);var d=New("Assembly.ASMDOT");')
cs=cs.replace('foreach(var v in new[]{','sw.DocumentVisible(true,1);foreach(var v in new[]{')
put('B_recover.cs',cs)
sup=read('B_supplement_method.txt').replace('40312',pid).replace('missing_hub','hub')
a=cs.index('static void Run()');b=cs.index('public static string MainRun(',a)
put('B_supplement.cs',cs[:a]+sup+'\n '+cs[b:])
for role in ['recover','supplement']:
 put('B_'+role+'.ps1',read('B_run.ps1').replace('B_native.cs','B_'+role+'.cs'))
print(pid,len(rows))