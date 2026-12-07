import json
for f in [1,10,30,100]:
 print(json.dumps(dict(detuning_MHz=f,gradient_T_m=f*1e6/(28e9*5.768e-9),field_difference_T=f/28000)))
