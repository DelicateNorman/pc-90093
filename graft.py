"""Instrument only the choice of rows in the search. The second DFS checks
the returned hints, without trusting the choice of cuts or omitted branches."""
from pathlib import Path
def generate():
    source=Path('exhaust.cpp').read_text().split(' void dfs(){')[0]
    edits=[
      ('struct Work{','''struct Work{
 int number=0,basepoint=-1;
 int offset[32],rowids[3200],nextid=0;
 void hint(int row){
    if(number>=30)abort();
    offset[number++]=nextid;
    if(row>=0)rowids[nextid++]=row;
    else{if(size<1||size>100)abort();copy_n(patch,size,rowids+nextid);nextid+=size;}
    offset[number]=nextid;
 }'''),
      ('I mask=live(r);if(!mask)return 0;', 'I mask=live(r);if(!mask){basepoint=r;return 0;}'),
      ('if(!alloc[r]){', 'if(!alloc[r]){hint(r);'),
      ('if(build(odd[i],0,d)){','if(build(odd[i],0,d)){hint(-1);'),
      ('return expand(choose,lb,b,out);','basepoint=choose;return expand(choose,lb,b,out);')]
    for old,new in edits:
        if source.count(old)!=1:raise ValueError(old)
        source=source.replace(old,new)
    return source+'};\n'+Path("audit.inc").read_text()
if __name__=="__main__":print(generate())
