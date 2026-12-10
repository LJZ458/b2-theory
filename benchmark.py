import compare as c, pandas as pd
v=pd.read_csv('/mnt/data/catar_caltech_validation.csv'); v=v[v.Z==82].copy()
for e in v.energy_keV.unique():
 r=c.run(e,'DHFS'); d={x['a'] if x['a']==x['b'] else ''.join(sorted([x['a'],x['b']])):x['value'] for x in r['parameters'] if x['rank']==2}
 for i,row in v[v.energy_keV==e].iterrows():
  key={'M1E2':'E2M1'}.get(row.multipole,row.multipole); val=d[key]; v.loc[i,'DHFS_raw']=val; v.loc[i,'DHFS_sign_aligned']=val*(-1 if len(key)>2 else 1)
v['DHFS_difference']=v.DHFS_sign_aligned-v.Caltech; v.to_csv('pb_caltech_comparison.csv',index=False)
for m,g in v.groupby('multipole'):
 print(m,*(round((g[col]**2).mean()**.5,6) for col in ['difference','DHFS_difference']),round(g.DHFS_difference.abs().max(),6))
print('total',len(v), (v.difference.abs()<.01).sum(),(v.DHFS_difference.abs()<.01).sum()); print('RMS', (v.difference.pow(2).mean())**.5,(v.DHFS_difference.pow(2).mean())**.5)
for m in ['Gaspar','DHFS']:
 r=c.run(1063.656,m); print(m,r['icc'],[x for x in r['parameters'] if x['rank'] in [2,4] and x['a'] in ['M4','E5']]);
