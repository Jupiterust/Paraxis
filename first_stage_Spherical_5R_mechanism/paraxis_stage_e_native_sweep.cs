static object Sweep(string task,string output,string label) {
  var rows=File.ReadAllLines(Path.Combine(task,label=="SweepAnkle"?"FootSweep.tsv":"Sweep.tsv")).Select(Row).ToArray();
  var pairList=rows.Where(x=>x[0]=="pair").Select(x=>new[]{x[1],x[2]});
  var bodyRows=rows.Where(x=>x[0]=="body");
  if(label=="SweepTrack"){
     pairList=pairList.Where(x=>x[0]=="body_track"&&x[1]=="L.G2_L1");
     bodyRows=bodyRows.Where(x=>x[1].StartsWith("E5_T_"));
  } else if(label=="SweepUpper") {
     pairList=pairList.Where(x=>x.All(k=>k=="body_track"||k.EndsWith("_L1")||k.EndsWith("_L4")||
       k.EndsWith("_L2")||k.EndsWith("_L3")||k.EndsWith(".L1")||k.EndsWith(".L4")||k.EndsWith(".L2")||k.EndsWith(".L3")));
     bodyRows=bodyRows.Where(x=>x[1].StartsWith("E5_U_")||x[1].StartsWith("E5_V_")||x[1].StartsWith("E5_S_"));
  } else if(label=="SweepHorizontalUpper") {
     pairList=pairList.Where(x=>x[0]=="body_track");
     bodyRows=bodyRows.Where(x=>x[1].StartsWith("E5_H_"));
  } else if(label=="SweepSegment"||label=="SweepRight"||label=="SweepRegress") {
     var keys=new[]{"input2","DP","input1","CPE","sole","main_wheel","aux_tire","C_envelope","aux_carrier"};
     pairList=pairList.Where(x=>x.All(k=>keys.Contains(k.Split('.').Last()))||label=="SweepRegress"&&x[0]=="body_track");
     if(label=="SweepRegress")bodyRows=bodyRows.Where(x=>x[1].StartsWith("E5_R_"));
     else {
       int start=label=="SweepSegment"?213:295;
       int end=label=="SweepSegment"?255:393;
       bodyRows=bodyRows.Where(x=>x[1].StartsWith("E5_H_")&&(int.Parse(x[1].Substring(5))>=start&&int.Parse(x[1].Substring(5))<=end));
     }
  }
  var pairs=pairList.ToArray();
  var used=new HashSet<string>(pairs.SelectMany(x=>x));
  var moving=bodyRows.Where(x=>used.Contains(x[2])).ToArray();
  var library=new Dictionary<string,IBody2>();
  var documents=new List<string>();
  sw.DocumentVisible(false,1);
  try {
    foreach(var stem in moving.Select(x=>x[3]).Distinct()) {
      var part=Path.Combine(output,"Parts",stem+".SLDPRT");
      Console.Error.WriteLine(label+" load "+stem);
      var doc=Open(part,true);
      if(own)documents.Add(doc.GetTitle());
      library.Add(stem,(IBody2)PartBodies(doc).Single().Copy());
    }
    int kept=0;
    var profiles=new List<object>();
    foreach(var group in moving.GroupBy(x=>x[1])) {
      if(label=="SweepFocus" && !group.Key.StartsWith("E5_U_") && !group.Key.StartsWith("E5_S_")) {
        int ix;
        if(!group.Key.StartsWith("E5_H_")||!int.TryParse(group.Key.Substring(5),out ix))continue;
        if(!((ix>=210&&ix<=267)||(ix>=294&&ix<=298)||(ix>=375&&ix<=393)||ix==100))
          continue;
      }
      var models=new Dictionary<string,IBody2>();
      var bounds=new Dictionary<string,double[]>();
      foreach(var item in group) {
        var b=(IBody2)library[item[3]].Copy();
        Need(b.ApplyTransform(TF(item.Skip(4).Select(Num).ToArray())),"Sweep transform "+group.Key+"/"+item[2]);
        models[item[2]]=b;
        bounds[item[2]]=Bounds(b);
      }
      var readings=new List<object>();
      foreach(var p in pairs) {
        if(!models.ContainsKey(p[0])||!models.ContainsKey(p[1]))continue;
        double lower=Lower(bounds[p[0]],bounds[p[1]]);
        // A separating bounding-box slab proves these native solids disjoint.
        // Where they can overlap, call the SolidWorks Parasolid body Boolean.
        var b=lower>1e-7?D("volume_mm3",0.0,"boolean_code",null):
                        (Dictionary<string,object>)Intersection(models[p[0]],models[p[1]]);
        b.Add("pair",p);
        b.Add("exact_positive_overlap_test",lower<=1e-7);
        b.Add("aabb_lower_mm",lower);
        readings.Add(b);
      }
      profiles.Add(D("id",group.Key,"pairs",readings));
      if(++kept%10==0)Console.Error.WriteLine(label+" checked "+kept+" poses");
      if(kept%24==0)GC.Collect();
    }
    return profiles;
  } finally {
    foreach(var d in documents)sw.CloseDoc(d);
    sw.DocumentVisible(true,1);
  }
}

static object Seed(string task,string output) {
  var file=Path.Combine(output,"E5_H_254.SLDASM");
  var doc=Open(file,true);
  var opened=own;
  try {
    var rows=Comps(doc).Where(c=>c.GetSuppression()!=0)
      .Select(c=>D("name",c.Name2,"path",c.GetPathName(),"transform",At(c))).ToArray();
    return D("file",file,"components",rows);
  } finally {
    if(opened)sw.CloseDoc(doc.GetTitle());
  }
}
