from pathlib import Path
import csv,json,math

out=Path(__file__).resolve().parents[1]
for sub in ['results','validation']: (out/sub).mkdir(parents=True,exist_ok=True)
p=.01; frequency=.356; gamma=3; shape=5.45; endpoint=1.03
md=shape*endpoint**gamma/(shape-gamma)
w=1+frequency*(md-1)
mu=1+p*(w-1)
rows=[];paths=[]
for name,stay in [('iid',p),('persistent',.5)]:
    enter=p*(1-stay)/(1-p)
    physical=[(1-p)*(1-enter),(1-p)*enter,p*(1-stay),p*stay]
    expected_sdf=[1,w,w,w*w]
    state_prices=[pr*v for pr,v in zip(physical,expected_sdf)]
    bond10=sum(state_prices)
    forward=[v/bond10 for v in state_prices]
    assert abs(sum(physical)-1)<1e-14 and abs(sum(forward)-1)<1e-14
    assert abs(physical[1]+physical[3]-p)<1e-14
    assert abs(physical[2]+physical[3]-p)<1e-14
    q5=p*w/mu
    events=[('5y',p,q5),('10y',physical[3],forward[3]),('5y5y',p,forward[1]+forward[3])]
    for horizon,P,Q in events:
        rows.append(dict(specification=name,horizon=horizon,P=P,Q=Q,ratio=P/Q,bond5=mu,bond10=bond10))
    for state,P,S,Q in zip(['LL','LH','HL','HH'],physical,state_prices,forward):
        paths.append(dict(specification=name,state=state,P=P,state_price=S,Q10=Q))
    if name=='iid':
        assert abs(bond10-mu**2)<1e-14
        assert abs(events[1][1]/events[1][2]-(mu/w)**2)<1e-14
        assert abs(events[2][1]/events[2][2]-mu/w)<1e-14
    else:
        assert events[2][1]/events[2][2]<mu/w

# The ten-year strict 4% event is HH: mixed log inflation is 3.5%.
low=.02;high=.05;cut=.04
assert (low+high)/2<cut<high
for fn,data in [('horizon_ratios.csv',rows),('path_prices.csv',paths)]:
    with (out/'results'/fn).open('w') as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator="\n");writer.writeheader();writer.writerows(data)
parameters=dict(p=p,conditional_loss_frequency=frequency,gamma=gamma,pareto_shape=shape,
 pareto_endpoint=endpoint,conditional_sdf_loss_mean=md,high_state_sdf_mean=w,
 block_sdf_mean=mu,HRR_rare_event_approximation=1/w,
 inflation_low=low,inflation_high=high,threshold=cut,
 independent_stay=p,persistent_stay=.5,persistent_enter=p*.5/(1-p))
(out/'results/parameters.json').write_text(json.dumps(parameters,indent=2)+'\n')
(out/'validation/calculation.json').write_text(json.dumps(dict(
 full_terminal_normalizers=True,marginals_preserved=True,conditional_loss_calibration_fixed=True,
 path_probabilities_sum_to_one=True,strict_ten_year_event='HH',no_estimation=True),indent=2)+'\n')
print(json.dumps(dict(parameters=parameters,results=rows),indent=2))
