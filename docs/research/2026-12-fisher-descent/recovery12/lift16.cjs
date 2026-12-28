"use strict";
const {audit,solveValues}=require("./lift12.cjs");
const c=require("./lift16.json");
if(process.argv.length===2) console.log(audit(c,16));
else {
  const {extra,values}=JSON.parse(require("node:fs").readFileSync(process.argv[2],"utf8"));
  console.log(JSON.stringify(solveValues(c,extra,values,16),null,2));
}
