import math

def validate_trial_records(lines,start,end):
    rows={};meta=[]
    for l in lines:
        q=l.split()
        if not q:continue
        if q[0]=='U10R_METADATA':meta.append([float(v) for v in q[1:]])
        if q[0]=='U10R_TRIAL_AUDIT':
            k=int(q[1]);v=[float(x) for x in q[2:]]
            if k in rows or len(v)!=5 or not all(math.isfinite(x) and x>=0 for x in v) or max(v[:4])>1e-12 or v[4]!=0:raise ValueError('strict trial gate at '+str(k))
            rows[k]=v
    if set(rows)!=set(range(start-2,end+1)):raise ValueError('missing or unexpected trial gate records')
    if len(meta)!=1 or len(meta[0])!=5 or not all(math.isfinite(x) for x in meta[0]) or meta[0][0]!=0 or max(meta[0][1:3])>1e-14:raise ValueError('metadata gate')
    return dict(zip(['velocity_shared','pressure_shared','velocity_masked','pressure_masked'],[max(rows[k][j] for k in range(start+1,end+1)) for j in range(4)]))
