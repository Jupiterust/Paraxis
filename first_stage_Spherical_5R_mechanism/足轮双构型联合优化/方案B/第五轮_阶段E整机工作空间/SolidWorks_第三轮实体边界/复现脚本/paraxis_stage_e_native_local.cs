 static void InsertLocalParts(IModelDoc2 model,IAssemblyDoc assembly,Dictionary<string,IComponent2> roles,
                              string[][] table,string folder) {
   var adds=table.Where(x=>x[0]=="add").ToArray();
   var paths=adds.Select(x=>Path.GetFullPath(Path.Combine(folder,x[2]+".SLDPRT"))).ToArray();
   var transforms=adds.SelectMany(x=>x.Skip(3).Select(Num)).ToArray();
   var coordinates=adds.Select(x=>"").ToArray();
   var built=Arr(assembly.AddComponents3(paths,transforms,coordinates)).Cast<IComponent2>().ToArray();
   Need(built.Length==adds.Length,"Number of inserted components "+built.Length+" expected "+adds.Length);
   for(int i=0;i<adds.Length;i++){
     var row=adds[i];
     var c=built[i];
     var tf=row.Skip(3).Select(Num).ToArray();
     Need(c!=null&&string.Equals(c.GetPathName(),paths[i],StringComparison.OrdinalIgnoreCase),
          "Inserted reference "+row[1]);
     Fix(model,c,false);
     c.Transform2=TF(tf);
     Need(tf.Zip(At(c),(a,b)=>System.Math.Abs(a-b)).Max()<1e-8,"Local pose readback "+row[1]);
     Fix(model,c,true);
     roles.Add(row[1],c);
   }
 }
