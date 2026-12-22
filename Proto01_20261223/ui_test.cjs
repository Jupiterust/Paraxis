const fs=require('fs'),vm=require('vm'),assert=require('assert')
let h=fs.readFileSync('Proto01.html','utf8')
function elem(){return {items:[],value:'',replaceChildren(){this.items=[]},appendChild(n){this.items.push(n)}}}
let nodes={},node=k=>nodes[k]??=elem()
vm.runInNewContext(h.split('<script>')[1].split('</script>')[0],{document:{getElementById:node,createElement:elem,querySelector:node}})
assert(node('metrics').innerHTML.includes("346.347"))
node('plans').items[1].onclick()
assert(node('metrics').innerHTML.includes("382.332"))
for(let [i,n] of [8,18,95,18,153,110].entries()){
 node('tabs').items[i].onclick()
 assert.equal(node('tbody').items.length,n)
}
node('search').value='Pair_main28P8';node('search').oninput()
assert.equal(node('tbody').items.length,1)
console.log('PASS JS DOM stub, two plans, six tabs, search. Rendering untested.')
