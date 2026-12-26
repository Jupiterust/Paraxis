const vm=require('vm'),fs=require('fs'),assert=require('assert');
const t=fs.readFileSync('Integration16.html','utf8').split('<script>')[1].split('</script>')[0];
let nodes={}; const el=id=>nodes[id]??={value:1100,setAttribute(k,v){this[k]=v}};
vm.runInNewContext(t,{document:{getElementById:el}});
for(const p of [0,2])for(const q of [0,1]){
 el('p'+p).onclick(); el('q'+q).onclick();el('peak').onclick();
 assert(el('live').innerHTML.includes('84.')); assert(!el('g').innerHTML.includes('NaN'));
 el('clip').onclick();assert(el('live').innerHTML.includes('24.9'));
 assert(el('stats').innerHTML.includes('<strong>'+[[1,0],[30,31]][p/2][q]+'.0</strong>'));
 for(let i of [0,3999]){el('slider').value=i;el('slider').oninput();assert(!el('live').innerHTML.includes('NaN'))}
}
assert(el('tbl').innerHTML.split('<tr>').length===7);
console.log('PASS offline UI x 4 settings, peak jump and endpoints')

