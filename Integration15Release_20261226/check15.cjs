const fs=require('fs'),vm=require('vm'),assert=require('assert');
const src=fs.readFileSync(__dirname+'/Integration15.html','utf8').split('<script>')[1].split('</script>')[0];
const db={};for(const name of 'sim run plan ax desc stats diag chart edge events'.split(' '))db[name]={value:'Pair',innerHTML:''};
const ctx={document:{getElementById:id=>db[id]}};
vm.runInNewContext(src,ctx);
for(const [name,n] of [['sim',15],['run',14],['plan',2]]){
 const vals=name=='plan'?['Pair','U27']:[...db[name].innerHTML.matchAll(/<option>(.*?)<\/option>/g)].map(m=>m[1]);
 assert.equal(vals.length,n);
 for(const v of vals){db[name].value=v;db[name].onchange();
  for(const key of ['ax','stats','diag','chart','desc','edge','events'])assert(db[key].innerHTML&&!/undefined|NaN|Infinity/.test(db[key].innerHTML),key);
  assert.equal(db.ax.innerHTML.split('<tr>').length,14);
  assert.equal(db.chart.innerHTML.split('<polyline').length,3);
 }
}
console.log('Dashboard checked 15 + 14 + 2 views');
