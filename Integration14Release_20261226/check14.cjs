const vm=require('vm'),fs=require('fs');
const html=fs.readFileSync('Integration14.html','utf8'),d={};
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0]+`
let n=0;for(let p of Object.keys(poses)){pose.value=p;options();for(let k of Object.keys(db[p])){mode.value=k;for(let i=1;i<=6;i++){field.value=String(i);load();for(let h of [0,time.max]){time.value=h;draw();if(!el('chart').innerHTML.includes('polyline')||/NaN|undefined|Infinity/.test(el('chart').innerHTML+el('note').textContent+el('live').textContent))throw Error(p+k)}n++}}}console.log('Views',n)`,{document:{getElementById:k=>d[k]??=( {value:''} )},console});
