"""Read-only weather QC. Usage: python checker.py PACK_FOLDER."""
import argparse
from pathlib import Path
import math
import pandas as pd
import numpy as np

CHANNELS = ['temp_c','rh_pct','pressure_hpa','wind_kmh','wind_dir_deg','rain_mm','ghi_wm2']
COLS = ['station_id','channel','start_utc','end_utc','issue','action','note']
LIMITS = {'temp_c':(-60,60),'rh_pct':(0,103),'pressure_hpa':(500,1100),'wind_kmh':(0,200),'wind_dir_deg':(0,360),'rain_mm':(0,np.inf),'ghi_wm2':(-10,1500)}
FLAGS=[]
ROW_FLAGS={}
PERSISTENCE=0.70  # conservative heuristic, not a physical limit
MIN_LONG_DAYS=7

def fmt(t):
    return '' if pd.isna(t) else pd.Timestamp(t).strftime('%Y-%m-%d %H:%M')

def emit(s,c,a,b,issue,action,note):
    FLAGS.append(dict(zip(COLS,[s,c,fmt(a),fmt(b),issue,action,note])))
    print(f'  {s} {c}: {issue} [{action}] {note}')

def groups(mask,t=None,dt=None):
    ids=np.flatnonzero(np.asarray(mask,dtype=bool))
    if not len(ids): return []
    cut=np.diff(ids)!=1
    if t is not None:
        cut |= np.asarray(t.iloc[ids[1:]].reset_index(drop=True)-t.iloc[ids[:-1]].reset_index(drop=True)!=dt)
    return np.split(ids,np.flatnonzero(cut)+1)

class Station:
    def __init__(self,s,path,m):
        self.id=s; self.m=m
        self.dt=pd.Timedelta(minutes=float(m['logger_interval_min']))
        if self.dt<=pd.Timedelta(0): raise ValueError('invalid interval')
        raw=pd.read_csv(path); self.d=raw.copy(); self.d['row']=np.arange(len(raw))
        self.d['raw']=pd.to_datetime(raw.timestamp_utc,errors='coerce',utc=True).dt.tz_localize(None)
        self.d['t']=self.d.raw; self.dup=raw.duplicated().to_numpy()
        for c in CHANNELS: self.d[c]=pd.to_numeric(raw[c],errors='coerce') if c in raw else np.nan
        self.pos=(float(m.get('lat',np.nan)),float(m.get('lon',np.nan)))
        self.gps=pd.DataFrame(); self.near=[]; self.clock=False; self.pending=[]
    def flag(self,c,ids,issue,action,note):
        if not len(ids): return
        r=self.d.iloc[ids]; rows=r.row.to_numpy(); spans=groups(np.isin(np.arange(len(self.original)),rows)) if hasattr(self,'original') else []
        rr=','.join(str(x[0]+2) if len(x)==1 else f'{x[0]+2}-{x[-1]+2}' for x in spans) if spans else ','.join(map(str,rows+2))
        emit(self.id,c,r.raw.iloc[0],r.raw.iloc[-1],issue,action,f'Spreadsheet rows {rr}: {note}')
        if action=='exclude' and c in CHANNELS:
            ROW_FLAGS[len(FLAGS)-1]=(self.id,c,rows.copy(),note)
        if action=='exclude': self.d.loc[self.d.index[ids],CHANNELS if c=='all' else [c]]=np.nan
    def mask(self,c,mask,issue,action,note):
        for ids in groups(mask,self.d.t,self.dt): self.flag(c,ids,issue,action,note)
    def series(self,c): return self.d.set_index('t')[c]

def gps_read(path):
    records=[]
    if not path.exists(): return pd.DataFrame()
    def coord(v,h):
        x=float(v); deg=int(x//100); minute=x-deg*100
        if not 0<=minute<60 or h not in ('N','S','E','W'): raise ValueError()
        return (deg+minute/60)*(-1 if h in ('S','W') else 1)
    with path.open(errors='replace') as f:
        for line in f:
            try:
                logger,sentence=line.strip().split(',',1); body,cs=sentence[1:].rsplit('*',1)
                if not sentence.startswith('$'): continue
                check=0
                for ch in body: check ^= ord(ch)
                if check!=int(cs,16): continue
                p=body.split(',')
                if not p[0].endswith('RMC') or p[2]!='A': continue
                utc=pd.to_datetime(p[9]+p[1].split('.')[0],format='%d%m%y%H%M%S')+pd.Timedelta(seconds=float('0.'+p[1].split('.')[1]) if '.' in p[1] else 0)
                log=pd.to_datetime(logger,utc=True).tz_localize(None)
                lat,lon=coord(p[3],p[4]),coord(p[5],p[6])
                if abs(lat)>90 or abs(lon)>180: continue
                records.append((log,utc,(log-utc).total_seconds(),lat,lon))
            except (ValueError,IndexError,TypeError,OverflowError): continue
    return pd.DataFrame(records,columns=['logger','utc','offset','lat','lon'])

def distance(a,b):
    p,q=np.radians(a),np.radians(b); h=np.sin((q[0]-p[0])/2)**2+np.cos(p[0])*np.cos(q[0])*np.sin((q[1]-p[1])/2)**2
    return 6371*2*np.arcsin(np.sqrt(np.clip(h,0,1)))

def peak(d):
    x=d.dropna(subset=['t','ghi_wm2']); x=x[x.ghi_wm2>0]
    if x.empty: return pd.Series(dtype=float)
    p=x.loc[x.groupby(x.t.dt.normalize()).ghi_wm2.idxmax(),'t']; return pd.Series(p.dt.hour.to_numpy()+p.dt.minute.to_numpy()/60,index=p.dt.normalize())

def wrap(h): return (h+12)%24-12

def clock(s):
    d=s.d; dt=s.dt.total_seconds(); jumps=np.flatnonzero((d.raw.diff().dt.total_seconds()<0).to_numpy() & ~s.dup)
    g=s.gps; changes=[]
    if not g.empty:
        for _,seg in g.groupby(g.offset.diff().abs().gt(dt/2).cumsum(),sort=False):
            off=float(seg.offset.median()); shift=round(off/dt)*dt
            print(f'  {s.id} GPS segment {seg.utc.iloc[0]}: n={len(seg)}, median={off:.2f}s, rounded={shift:.0f}s')
            changes.append((seg,shift))
        starts=[0]; reliable=True
        for (prev,old),(seg,new) in zip(changes,changes[1:]):
            if old==new: starts.append(starts[-1]); continue
            expected=seg.logger.iloc[0]; candidates=[i for i in jumps if i>starts[-1] and abs((d.raw.iloc[i]-expected).total_seconds())<=max(7200,abs(new-old)+dt) and abs((d.raw.iloc[i]-d.raw.iloc[i-1]).total_seconds()-dt-(new-old))<=dt]
            if candidates: starts.append(min(candidates,key=lambda i:abs((d.raw.iloc[i]-expected).total_seconds())))
            else:
                # Forward changes can be identified by the matching interval jump.
                dif=d.raw.diff().dt.total_seconds(); cand=np.flatnonzero((abs(dif-dt-(new-old))<=dt/2)&(abs((d.raw-expected).dt.total_seconds())<=7200)&~s.dup)
                cand=[i for i in cand if i>starts[-1]]
                if cand: starts.append(min(cand,key=lambda i:abs((d.raw.iloc[i]-expected).total_seconds())))
                else: reliable=False; break
        if reliable:
            for k,((seg,shift),a) in enumerate(zip(changes,starts)):
                b=starts[k+1] if k+1<len(starts) else len(d)
                if not shift or b<=a: continue
                ids=np.arange(a,b); d.loc[ids,'t']=d.loc[ids,'raw']-pd.Timedelta(seconds=shift)
                s.flag('all',ids,'clock offset','correct',f"GPS median offset {seg.offset.median():.1f} s; {'add' if shift<0 else 'subtract'} {abs(shift)/3600:g} h (recorded {fmt(d.raw.iloc[a])} = {fmt(d.t.iloc[a])} UTC; corrected end {fmt(d.t.iloc[b-1])} UTC)."); s.clock=True
        else: print('  GPS segment boundary could not be tied reliably to CSV rows')
    for i in jumps:
        if d.t.iloc[i]>d.t.iloc[i-1]: continue
        delta=(d.t.iloc[i-1]+s.dt-d.t.iloc[i]).total_seconds()/3600; shift=round(delta)
        before=peak(d.iloc[:i].tail(int(7*86400/dt))); after=peak(d.iloc[i:].head(int(7*86400/dt)))
        movement=wrap(after.median()-before.median()) if len(before)>=3 and len(after)>=3 else np.nan
        if g.empty and shift>=1 and abs(wrap(movement+shift))<=1:
            ids=np.arange(i,len(d)); d.loc[ids,'t']+=pd.Timedelta(hours=shift); s.clock=True
            s.flag('all',ids,'clock rollback','correct',f'Solar peak moved {movement:.2f} h; add {shift} h for UTC {fmt(d.t.iloc[i])} to {fmt(d.t.iloc[-1])}.')
        else: s.flag('all',[i],'backwards timestamp','keep',f'Rollback implies {delta:.2f} h shift but reliable correction is unavailable.')

def solar(s):
    if s.clock or not np.isfinite(s.pos[1]): return
    p=peak(s.d.loc[~s.dup]);
    if p.empty: return
    b=2*np.pi*(p.index.dayofyear-81)/364; e=9.87*np.sin(2*b)-7.53*np.cos(b)-1.5*np.sin(b)
    residual=pd.Series(wrap(p.to_numpy()-(12-s.pos[1]/15-e/60)),index=p.index)
    for _,w in residual.groupby(pd.Grouper(freq='7D',origin='start_day')):
        if len(w)>=3 and abs(w.median())>1:
            ids=np.flatnonzero(s.d.t.dt.normalize().isin(w.index)); s.flag('all',ids,'solar timing mismatch','keep',f'Median daily sunlight peak differs from solar noon by {w.median():.2f} h over {len(w)} days.')

def prepare(s):
    for ids in groups(s.dup): s.flag('all',ids,'duplicate records','exclude',f'{len(ids)} exact copied records; retain first occurrence.')
    s.d=s.d.loc[~s.dup & s.d.t.notna()].sort_values('t',kind='stable').reset_index(drop=True)
    conflict=s.d.t.duplicated(False); s.mask('all',conflict,'conflicting timestamps','keep','Distinct records share a working timestamp; omitted from comparisons.')
    s.d=s.d.loc[~conflict].reset_index(drop=True)
    for i in np.flatnonzero(s.d.t.diff()>s.dt):
        a,b=s.d.t.iloc[i-1],s.d.t.iloc[i]; n=int((b-a)//s.dt)-1
        if n>0:
            rawstart=s.d.raw.iloc[i-1]+s.dt; rawend=rawstart+(n-1)*s.dt
            emit(s.id,'all',rawstart,rawend,'missing observations','exclude',f'Between spreadsheet rows {s.d.row.iloc[i-1]+2} and {s.d.row.iloc[i]+2}: {n} missing slots in UTC {fmt(a+s.dt)} to {fmt(a+n*s.dt)}; data may remain on logger.')

def physical(s):
    for c,(lo,hi) in LIMITS.items():
        x=s.d[c]; s.mask(c,(x<lo)|(x>hi),'physical range','exclude',f'Values outside allowed range {lo} to {hi}.')

def spikes(s):
    d=s.d; x=d.temp_c; a=x-x.shift(); b=x-x.shift(-1); contiguous=d.t.diff().eq(s.dt)&d.t.diff().shift(-1).eq(s.dt)
    s.mask('temp_c',contiguous&((a.gt(10)&b.gt(10))|(a.lt(-10)&b.lt(-10))),'temperature spike','exclude','Reading differs by more than 10 C in the same direction from both adjacent readings.')

def flat(s):
    d=s.d
    for c in ['temp_c','pressure_hpa','rh_pct','wind_kmh','ghi_wm2']:
        x=d[c]; valid=x.notna()
        if c=='rh_pct': valid &= x<99
        if c=='wind_kmh': valid &= x>0
        if c=='ghi_wm2':
            # Positive solar elevation from approximate declination and hour angle.
            lat,lon=s.pos
            if not np.isfinite(lat+lon): continue
            day=d.t.dt.dayofyear; b=2*np.pi*(day-81)/364; e=9.87*np.sin(2*b)-7.53*np.cos(b)-1.5*np.sin(b)
            dec=np.radians(23.44*np.sin(2*np.pi*(day-81)/365)); h=np.radians(15*(d.t.dt.hour+d.t.dt.minute/60+lon/15+e/60-12)); elev=np.sin(np.radians(lat))*np.sin(dec)+np.cos(np.radians(lat))*np.cos(dec)*np.cos(h)
            valid &= elev>0
        labels=(x.ne(x.shift())|d.t.diff().ne(s.dt)|~valid|~valid.shift(fill_value=False)).cumsum()
        for _,r in d.loc[valid].groupby(labels[valid]):
            if r.t.iloc[-1]-r.t.iloc[0]>=pd.Timedelta(hours=3): s.flag(c,r.index.to_numpy(),'stuck sensor','exclude',f'Constant value {r[c].iloc[0]:g} for {r.t.iloc[-1]-r.t.iloc[0]}.')

def reference(s,c):
    if len(s.near)<2: return pd.Series(np.nan,index=s.d.t)
    a=pd.concat([n.series(c) for n in s.near],axis=1).reindex(s.d.t); return a.median(axis=1).where(a.count(axis=1)>=2)

def humidity(s):
    ref=reference(s,'rh_pct').to_numpy(); d=s.d
    # Preserve high readings above 100 as evidence of persistence, not as reference values.
    for ids in groups(s.high.reindex(d.row).fillna(False).to_numpy(),d.t,s.dt):
        if d.t.iloc[ids[-1]]-d.t.iloc[ids[0]]<pd.Timedelta(hours=12): continue
        low=ids[ref[ids]<90]; print(f'  RH run {len(ids)} rows, neighbour median {np.nanmedian(ref[ids]):.2f}')
        if len(low):
            bad=ids[(ids>=low[0]) & d.rh_pct.iloc[ids].notna().to_numpy()]
            for g in groups(np.isin(np.arange(len(d)),bad),d.t,s.dt): s.flag('rh_pct',g,'stuck high humidity','exclude',f'High RH run persisted after neighbour median fell below 90% (run median {np.nanmedian(ref[ids]):.2f}%).')
        elif np.isfinite(ref[ids]).all() and (ref[ids]>=90).all(): s.flag('rh_pct',ids,'plausible saturation','keep','RH at least 99% for 12 h or more with neighbour median at least 90% throughout.')

def daily_rain(s):
    x=s.series('rain_mm'); count=x.resample('D').count(); return x.resample('D').sum(min_count=1).where(count==pd.Timedelta(days=1)/s.dt)

def rain(s,totals):
    d=s.d; mask=(d.rain_mm>=2)&(d.ghi_wm2>400)&(d.rh_pct<50); bad=[]
    for i in np.flatnonzero(mask):
        t=d.t.iloc[i]; windows=[n.series('rain_mm').loc[t-pd.Timedelta(hours=1):t+pd.Timedelta(hours=1)] for n in s.near]
        if len(windows)>=2 and all(len(w)>0 and w.notna().all() and (w==0).all() for w in windows): bad.append(i)
    s.mask('rain_mm',np.isin(np.arange(len(d)),bad),'rain in dry sunshine','exclude','Rain at least 2 mm with GHI above 400, RH below 50% and no neighbour rain within one hour.')
    if len(s.near)<2:return
    peers=pd.concat([totals[n.id] for n in s.near],axis=1); ref=peers.median(axis=1).where(peers.count(axis=1)>=2); own=totals[s.id].reindex(ref.index); wet=(own==0)&(ref>=5)
    # Follow a complete zero-rain episode from its first qualifying wet day.
    for ids in groups(own.eq(0)):
        qualifying=ids[wet.iloc[ids].to_numpy()]
        if not len(qualifying): continue
        ids=ids[ids>=qualifying[0]]; days=ref.index[ids]
        missed=ref.iloc[ids].sum(); later=own.loc[days[-1]+pd.Timedelta(days=1):days[-1]+pd.Timedelta(days=3)]
        matches=later[(later>=.5*missed)&(later<=1.5*missed)&(later>=2)]
        consecutive=any(len(g)>=2 for g in groups(wet.iloc[ids]))
        print(f'  {s.id} rain episode {days[0].date()} to {days[-1].date()}: wet days={len(qualifying)}, estimated missed={missed:.2f} mm, consecutive={consecutive}, discharge match={bool(len(matches))}')
        if not consecutive and not len(matches): continue
        note=f'Zero rain over {len(days)} days with {len(qualifying)} wet reference days, neighbour estimated total {missed:.2f} mm'
        if len(matches): note+=f'; later daily total {matches.iloc[0]:.2f} mm on {matches.index[0].date()} matches possible delayed discharge'
        s.mask('rain_mm',d.t.dt.normalize().isin(days),'possible blocked gauge','exclude',note+'.')

def pair_daily(s,n,c):
    p=pd.concat([s.series(c),n.series(c)],axis=1,join='inner').dropna(); p.columns=['a','b']; daily=p.resample('D').mean(); return (daily.a/daily.b.replace(0,np.nan)) if c=='wind_kmh' else daily.a-daily.b

def steps(s,c,series):
    if len(series)<2:return
    candidates={}
    for n,x in series:
        scale=x.diff().abs().median(); before=x.shift(1).rolling(4,min_periods=4).mean(); after=x.iloc[::-1].rolling(4,min_periods=4).mean().iloc[::-1]; delta=after-before
        for day in delta.dropna().index:
            v=delta[day]; score=abs(v)/scale if scale>0 else (np.inf if v else 0)
            if score>4: candidates.setdefault(day,[]).append((n,v,score,before[day],after[day],scale))
    ranked=[]
    for day,items in candidates.items():
        for sign in [-1,1]:
            same=[x for x in items if np.sign(x[1])==sign]
            if len(same)>=2: ranked.append((np.median([x[2] for x in same]),day,same))
    if not ranked:return
    # Evaluate every corroborated daily candidate, including rejected ones.
    lookup={n.id:x for n,x in series}; accepted=[]
    for score,day,items in sorted(ranked,key=lambda q:q[0],reverse=True):
        passed=[]
        for n,v,sc,pre,post,scale in items:
            x=lookup[n.id]; left=x.loc[x.index<day].dropna(); right=x.loc[x.index>=day].dropna()
            long=right.mean()-left.mean(); retention=long/v
            ok=len(left)>=MIN_LONG_DAYS and len(right)>=MIN_LONG_DAYS and retention>=PERSISTENCE
            print(f'  {s.id} {c} {day.date()} vs {n.id}: score={sc:.2f}, short={v:.3f}, long={long:.3f}, retention={retention:.1%}, days={len(left)}/{len(right)}, pass={ok}')
            if ok: passed.append((n,v,sc,pre,post,scale))
        if len(passed)>=2: accepted.append((score,day,passed))
    if not accepted:return
    score,day,items=accepted[0]; d=s.d; refs=[]
    for n,*_ in items:
        a=s.series(c); b=n.series(c).reindex(a.index)
        if c=='wind_kmh':
            pair=pd.concat([a,b],axis=1).dropna().resample('h').mean(); z=pair.iloc[:,0]/pair.iloc[:,1].where(pair.iloc[:,1]>0)
        else: z=a-b
        refs.append(z)
    matrix=pd.concat(refs,axis=1); z=matrix.median(axis=1).where(matrix.count(axis=1)>=2)
    # Search +/-24 h; use a fixed +/-48 h evidence window and require
    # at least 12 h of valid samples on either side to avoid edge splits.
    window=z.loc[day-pd.Timedelta(days=2):day+pd.Timedelta(days=2)].dropna()
    times=window.index; values=window.to_numpy(); minimum=int(pd.Timedelta(hours=12)/(pd.Timedelta(hours=1) if c=='wind_kmh' else s.dt)); minimum=max(2,minimum)
    best=None
    for k in range(minimum,len(values)-minimum+1):
        t=times[k]
        if abs(t-day)>pd.Timedelta(days=1):continue
        left,right=values[:k],values[k:]; ml,mr=np.median(left),np.median(right)
        if np.sign(mr-ml)!=np.sign(items[0][1]):continue
        loss=np.abs(left-ml).sum()+np.abs(right-mr).sum()
        if best is None or loss<best[0]:best=(loss,t,ml,mr)
    if best is None:return
    loss,t,ml,mr=best; ids=np.flatnonzero((d.t>=t)&d[c].notna())
    if not len(ids):return
    delta=float(mr-ml); factors=[x[3]/x[4] for x in items if x[4]>0 and x[3]>0]; factor=float(np.median(factors)) if factors else np.nan
    stable=True
    for n,v,sc,pre,post,scale in items:
        x=lookup[n.id]; tail=x.loc[t.normalize()+pd.Timedelta(days=1):].dropna(); stable &= len(tail)>=7 and abs(tail.median()-post)<=abs(v)/2 and (tail-tail.median()).abs().median()<=abs(v)/2
    detail='; '.join(f'{n.id}: step {v:.3g}, score {sc:.3g}' for n,v,sc,*_ in items)
    print(f'  {s.id} {c}: refined split {fmt(t)}, L1 loss={loss:.3f}, local step={delta:.3f}, factor={factor:.3f}, stable={stable}')
    action='keep'; issue='possible sensor change'; fix='review calibration'
    if c=='wind_kmh':
        exact=next((f for f in [3.6,1/3.6] if abs(factor/f-1)<=.05),None)
        if stable and exact is not None: action='correct'; issue='wind unit mismatch'; fix=f'multiply by {exact:.12g}'
        elif stable: action='exclude'; issue='wind calibration change'; fix=f'estimated multiplier {factor:.3g}; verify instrument model before correction'
        else: fix=f'estimated multiplier {factor:.3g}; review calibration'
    elif stable and c=='pressure_hpa': action='correct'; issue='sensor offset change'; fix=f'subtract {delta:.4g} from subsequent values' if delta>=0 else f'add {-delta:.4g} to subsequent values'
    s.mask(c,np.isin(np.arange(len(d)),ids),issue,action,f'Candidate change {fmt(t)} with {detail}; stable={stable}; {fix}.')
    if action=='correct':
        if c=='wind_kmh': s.pending.append((c,ids,exact,True))
        else: s.pending.append((c,ids,delta,False))

def location(s):
    if s.gps.empty:return
    old=(float(s.m.get('lat',np.nan)),float(s.m.get('lon',np.nan))); dist=distance(old,s.pos)
    if dist>1 and len(s.d): s.flag('metadata',np.arange(len(s.d)),'location mismatch','correct',f'GPS median is {dist:.3f} km from metadata; replace ({old[0]:.4f}, {old[1]:.4f}) with ({s.pos[0]:.4f}, {s.pos[1]:.4f}).')

def cold(s,stations):
    others=[n for n in stations if n is not s and np.isfinite(float(n.m.get('elevation_m',np.nan)))]
    if not others or not len(s.d):return
    # Compare contemporaneous observations to avoid unequal recording periods.
    a=pd.concat([s.series('temp_c')]+[n.series('temp_c') for n in others],axis=1); a.columns=[s.id]+[n.id for n in others]; ref=a.iloc[:,1:].mean(axis=1); elev=a.iloc[:,1:].notna().mul([float(n.m['elevation_m']) for n in others],axis=1).sum(axis=1)/a.iloc[:,1:].count(axis=1); diff=(a[s.id]-ref).mean(); pred=(-6.5*(float(s.m.get('elevation_m',np.nan))-elev)/1000).where(a[s.id].notna()).mean()
    print(f'  {s.id} elevation: difference={diff:.2f} C predicted={pred:.2f} C')
    if diff<-5 and abs(diff-pred)<=2: s.flag('temp_c',np.arange(len(s.d)),'elevation explains cold','keep',f'Mean difference {diff:.2f} C agrees with lapse-rate prediction {pred:.2f} C.')

def safe(s,name,fn,*args):
    try: return fn(s,*args)
    except Exception as e: print(f'  WARNING {s.id} {name}: {type(e).__name__}: {e}')

def consolidate(stations):
    output=[f for i,f in enumerate(FLAGS) if i not in ROW_FLAGS]
    for st in stations:
        for c in CHANNELS:
            entries=[(i,r,n) for i,(sid,ch,r,n) in ROW_FLAGS.items() if sid==st.id and ch==c]
            if not entries:continue
            rows=np.unique(np.concatenate([r for _,r,_ in entries])); raw=st.original.raw
            cuts=(np.diff(rows)!=1)| (raw.iloc[rows[1:]].to_numpy()-raw.iloc[rows[:-1]].to_numpy()!=st.dt.to_timedelta64())
            for g in np.split(rows,np.flatnonzero(cuts)+1):
                relevant=[(i,n) for i,r,n in entries if np.intersect1d(g,r).size]
                issues=list(dict.fromkeys(FLAGS[i]['issue'] for i,_ in relevant)); notes=list(dict.fromkeys(n.rstrip('.') for _,n in relevant))
                rr=str(g[0]+2) if len(g)==1 else f'{g[0]+2}-{g[-1]+2}'
                issue=issues[0] if len(issues)==1 else 'combined sensor fault'
                output.append(dict(zip(COLS,[st.id,c,fmt(raw.iloc[g[0]]),fmt(raw.iloc[g[-1]]),issue,'exclude',f'Spreadsheet rows {rr}: '+ '; '.join(notes)+'.'])))
    return output

def main():
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('pack_folder',type=Path); folder=parser.parse_args().pack_folder
    meta=pd.read_csv(folder/'stations.csv',dtype={'station_id':str}).set_index('station_id'); stations=[]
    for path in sorted(folder.glob('*.csv')):
        if path.stem not in meta.index: continue
        try:
            s=Station(path.stem,path,meta.loc[path.stem]); s.original=s.d.copy(); s.high=s.d.rh_pct.ge(99); s.gps=gps_read(path.with_suffix('.nmea'))
            if not s.gps.empty: s.pos=tuple(s.gps[['lat','lon']].median())
            stations.append(s); print(f'{s.id}: {len(s.d)} rows, {len(s.gps)} valid GPS fixes, interval {s.dt}')
        except Exception as e: print(f'WARNING {path.name}: {e}')
    for s in stations:
        s.near=sorted([n for n in stations if n is not s and np.isfinite(distance(s.pos,n.pos))],key=lambda n:distance(s.pos,n.pos))[:3]; print(f'{s.id} neighbours: '+', '.join(n.id for n in s.near))
    for fn in [clock,solar,prepare,physical,spikes,flat,humidity]:
        for s in stations: safe(s,fn.__name__,fn)
    totals={s.id:safe(s,'daily rain',daily_rain) for s in stations}
    for s in stations: safe(s,'rain',rain,totals)
    # Freeze pairwise evidence before applying any station calibration corrections.
    pairs={}
    for s in stations:
        for c in ['temp_c','pressure_hpa','rh_pct','wind_kmh']:
            pairs[s.id,c]=[(n,x) for n in s.near if (x:=safe(s,'pair comparison',pair_daily,n,c)) is not None]
    for s in stations:
        for c in ['temp_c','pressure_hpa','rh_pct','wind_kmh']: safe(s,'steps '+c,steps,c,pairs[s.id,c])
    for s in stations:
        for c,ids,v,multiply in s.pending:
            if multiply: s.d.loc[ids,c]*=v
            else: s.d.loc[ids,c]-=v
        safe(s,'location',location)
    for s in stations: safe(s,'elevation',cold,stations)
    out=pd.DataFrame(consolidate(stations),columns=COLS).sort_values(['station_id','start_utc'],kind='stable'); out.to_csv('flags.csv',index=False)
    for s in stations: print(f'{s.id}: {sum(out.station_id==s.id)} flags')
    print(f'Wrote {len(out)} flags to {Path.cwd()/"flags.csv"}')

if __name__=='__main__': main()
