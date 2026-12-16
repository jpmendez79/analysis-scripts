import matplotlib.pyplot as plt
import numpy as np

# auto pos_prob_uu = [idm2, baseline](double sin2_2theta_ee, double ig2, double Enu) {
#     double x = (( 1 + sqrt(1-sin2_2theta_uu) )/2);// solution of >1/2
#   double Delta = 1.267 * dm2 * baseline / Enu;
#   double cos_2Delta = cos(2*1.267 * dm2 * L / E);
#   double lambda = lambda =  (1.267 * dm2 * baseline / Enu * g2 / (4 * np.pi));
#   return 1 - 2*x*(1 - exp(-1 * lambda / 2) * cos_2Delta) + x*x*(1 - 2*exp(-1 * lambda / 2) * cos_2Delta +exp(-1 * lambda));
#  };

# g2 = 0.0
# sin2_2theta_uu = 0.3
# dm2 = 1.0
# l = 500
def prob_uu(sin2_2theta_uu, dm2, g2, L, E):
  if( E.any() == 0):
    E = 1e-20
  x = ((1+np.sqrt(1-sin2_2theta_uu))/2)
  Delta = 1.267*dm2*L/E
  cos_2Delta = np.cos(2*1.267*dm2*L/E)
  Lambda =  (1.267*dm2*g2*L/(8*np.pi*E))
  return 1-2*x*(1-np.exp(-1*Lambda)*cos_2Delta)+x*x*(1-2*np.exp(-1*Lambda)*cos_2Delta+np.exp(-2*Lambda))

def prob_uu_redo(sin2_2theta_uu, dm2, g2, L, E):
  if( E.any() == 0):
    E = 1e-20
  ue4_2 = ((1+np.sqrt(1-sin2_2theta_uu))/2)
  omega = 1.267*dm2*L/E
  return 1-2*ue4_2*(1-np.exp(-1*g2*omega/(8*np.pi))*np.cos(2*omega))+ ue4_2*ue4_2*(1-2*np.exp(-1*g2*omega/(8*np.pi))*np.cos(2*omega)+np.exp(-1*g2*omega/(4*np.pi)))

def prob_uu_redo_negative(sin2_2theta_uu, dm2, g2, L, E):
  if( E.any() == 0):
    E = 1e-20
  ue4_2 = ((1-np.sqrt(1-sin2_2theta_uu))/2)
  omega = 1.267*dm2*L/E
  return 1-2*ue4_2*(1-np.exp(-1*g2*omega/(8*np.pi))*np.cos(2*omega))+ ue4_2*ue4_2*(1-2*np.exp(-1*g2*omega/(8*np.pi))*np.cos(2*omega)+np.exp(-1*g2*omega/(4*np.pi)))

def prob_uu_redo_correct1(sin2_2theta_uu, dm2, g2, L, E):
  if( E.any() == 0):
    return 1
  ue4_2 = ((1-np.sqrt(1-sin2_2theta_uu))/2)
  omega = 1.267*dm2*L/E
  return 1-2*ue4_2*(1-np.exp(-1*g2*omega/(8*np.pi))*np.cos(2*omega))+ ue4_2*ue4_2*(1-2*np.exp(-1*g2*omega/(8*np.pi))*np.cos(2*omega)+np.exp(-1*g2*omega/(4*np.pi)))

def prob_uu_redo_correct0(sin2_2theta_uu, dm2, g2, L, E):
  if( E.any() == 0):
    return 0
  ue4_2 = ((1-np.sqrt(1-sin2_2theta_uu))/2)
  omega = 1.267*dm2*L/E
  return 1-2*ue4_2*(1-np.exp(-1*g2*omega/(8*np.pi))*np.cos(2*omega))+ ue4_2*ue4_2*(1-2*np.exp(-1*g2*omega/(8*np.pi))*np.cos(2*omega)+np.exp(-1*g2*omega/(4*np.pi)))

    # return 1 - 2*(( 1 + np.sqrt(1-sin2_2theta_uu) )/2)*(1 - np.exp(-1.267*g2*dm2*L/(8*np.pi*E)) * np.cos(2*1.267 * dm2 * L / E)) + (( 1 + np.sqrt(1-sin2_2theta_uu) )/2)*(( 1 + np.sqrt(1-sin2_2theta_uu) )/2)*(1 - 2*np.exp(-1.267*g2*dm2*L/(8*np.pi*E)) * np.cos(2*1.267 * dm2 * L / E) +np.exp(-2*1.267*g2*dm2*L/(8*np.pi*E)))

Enu = np.arange(1e-8, 2600, 100)
Enu[0] = 1e-20
for energy in Enu:
  print(energy)
# Ebins = Enu[:-1] + np.diff(jEnu) / 2
# Ebin = np.linspace(0, 2500, 25)
# prob_vanilla = [ 0.90827,0.791495,0.683105,0.671737,0.670445,0.656123,0.675616,0.618811,0.602799,0.65436,0.737746,0.791343,0.818095,0.807013,0.793964,0.756202,0.724678,0.674756,0.667189,0.61681,0.59309,0.574688,0.622519,0.528741,0.462431,0.532863]
prob_vanilla = np.array([ 0.90827,0.791495,0.683105,0.671737,0.670445,0.656123,0.675616,0.618811,0.602799,0.65436,0.737746,0.791343,0.818095,0.807013,0.793964,0.756202,0.724678,0.674756,0.667189,0.61681,0.59309,0.574688,0.622519,0.528741,0.462431])
prob_vanilla_52_76 = np.array([0.90827,0.791495,0.683105,0.671737,0.670445,0.656123,0.675616,0.618811,0.602799,0.65436,0.737746,0.791343,0.818095,0.807013,0.793964,0.756202,0.724678,0.674756,0.667189,0.61681,0.59309,0.574688,0.622519,0.528741,0.462431])
prob_vanilla_78_102 = np.array([0.806756,0.68045,0.689965,0.686747,0.690926,0.700604,0.706411,0.711748,0.731607,0.755717,0.765702,0.760995,0.746371,0.705763,0.679816,0.643437,0.594422,0.58448,0.548685,0.541706,0.523202,0.526478,0.524399,0.513365,0.535319])
prob_vanilla_78_102_ncprob1 = np.array([0.830747,0.692636,0.700716,0.69523,0.697791,0.706346,0.711494,0.716368,0.736477,0.760124,0.770653,0.765993,0.753492,0.712196,0.686558,0.650245,0.60151,0.591984,0.557898,0.548463,0.537625,0.538524,0.533255,0.522526,0.54060])
prob_vanilla_52_76_ncprob1 = np.array([0.968422,0.824855,0.706064,0.691585,0.687861,0.670705,0.688176,0.629973,0.613225,0.663981,0.747974,0.801641,0.829777,0.822888,0.805413,0.775516,0.74212,0.694473,0.675649,0.633306,0.625424,0.610552,0.651179,0.550499,0.489627])
prob_vanilla_52_76_ncprob0 = np.array([0.965412,0.800982,0.683497,0.669929,0.66833,0.652405,0.673141,0.614824,0.597011,0.652511,0.739681,0.795757,0.824071,0.816762,0.800318,0.766286,0.732958,0.682934,0.66946,0.619384,0.600863,0.580755,0.627241,0.528004,0.455828])
prob_vanilla_78_102_ncprob0 = np.array([0.814355,0.679746,0.68947,0.686102,0.690468,0.700445,0.70635,0.712023,0.732507,0.756813,0.767544,0.762799,0.749522,0.708033,0.682318,0.645004,0.595188,0.584994,0.54944,0.542145,0.523317,0.526218,0.524051,0.512752,0.532798])
prob_avg = prob_vanilla_52_76 + prob_vanilla_78_102
prob_avg = prob_avg / 2
prob_oscillaion = np.array([0.362619,0.832266,0.955199,0.383704,0.311385,0.688265,0.528971,0.996269,0.605363,0.309652,0.389335,0.632579,0.850175,0.971737,0.999066,0.959296,0.881168,0.786883,0.691099,0.602367,0.524966,0.460447,0.40875,0.368948,0.339709,0.31958])
# plt.plot(Enu, 1 - prob_uu(0.03, 3.4, 0, 374, Enu), label='g2=0')
# plt.plot(Enu, 1 - prob_uu(0.03, 3.4, 1*np.pi, 374, Enu), label='g2=1pi')
# plt.plot(Enu, 1 - prob_uu(0.03, 3.4, 2*np.pi, 374, Enu), label='g2=2pi')
# plt.plot(Enu, 1 - prob_uu(0.03, 3.4, 4*np.pi, 374, Enu), label='g2=4pi')k
# plt.plot(Enu, 1 - prob_uu(0.003, 3.4, 0, 374, Enu), label='ttt=.003')
# plt.plot(Enu, 1 - prob_uu(0.03, 3.4, 0, 374, Enu), label='ttt=.03')
# plt.plot(Enu, 1 - prob_uu(0.3, 3.4, 0, 374, Enu), label='ttt=.3')
# plt.plot(simple_uu(0.003, 1.2, 0, Enu))
# plt.plot(Enu, 1 - prob_uu(0.3, 3.4, 0, 374, Enu), label='dm2=3.4')
# plt.plot(Enu, 1 - prob_uu(0.3, 34, 0, 374, Enu), label='dm2=34')
# plt.plot(Enu, 1 - prob_uu(0.3, 99, 0, 374, Enu), label='dm2=99')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,0 ,470, Enu), label='Vanilla')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,0.05 ,470, Enu), label='g2=0.05')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,0.1 ,470, Enu), label='g2=0.1')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,0.2 ,470, Enu), label='g2=0.2')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,0.25 ,470, Enu), label='g2=0.2')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,0.35 ,470, Enu), label='g2=0.2')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,0.37 ,470, Enu), label='g2=0.37')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,0.47 ,470, Enu), label='g2=0.47')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,0.5 ,470, Enu), label='g2=0.5')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,1.00 ,470, Enu), label='g2=1.00')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,1.50 ,470, Enu), label='g2=1.50')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,2.00 ,470, Enu), label='g2=2.00')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,2.10 ,470, Enu), label='g2=2.10')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,2.20 ,470, Enu), label='g2=2.20')
# plt.plot(Enu, prob_uu(0.03349654392,  33.49654392,2.3 ,470, Enu), label='g2=2.30')
# plt.plot(Enu, prob_uu(0.0335657077030449, 33.49654392, 2.40349471342545 ,470, Enu), label='Fit 111050')
# plt.plot(Enu, prob_uu(0.00334960238308373,3.349654392,0.00607503045750174,470, Enu), label='Fit 37810')
# plt.plot(Enu, prob_uu(0.03349654392, 33.49654392, 2.326305067 ,470, Enu), label='Truth, g2=2.32')
# plt.plot(Enu, prob_uu(0.3, 5.3, 4*np.pi, 374, Enu), label='g2=4pi')
#plt.plot(Enu, 1- prob_uu(0.0018,5,0,470, Enu))

# plt.plot(Enu, prob_uu(0.02371, 1.884,0,470,Enu),     label="ttt=0.02371 dm2=1.884 g2=0")
# plt.plot(Enu, prob_uu(0.02371, 1.884,0.001,470,Enu), label="ttt=0.02371 dm2=1.884 g2=1e-3")
# plt.plot(Enu, prob_uu(0.02371, 1.884,0.002,470,Enu), label="ttt=0.02371 dm2=1.884 g2=2e-3")
# plt.plot(Enu, prob_uu(0.02371, 1.884,0.004,470,Enu), label="ttt=0.02371 dm2=1.884 g2=4e-3")
# plt.plot(Enu, prob_uu(0.02371, 1.884,0.008,470,Enu), label="ttt=0.02371 dm2=1.884 g2=8e-3")



# plt.plot(Enu, prob_uu(0.02371, 2.826,0.004,470,Enu), label="ttt=0.02371 dm2=2.826 g2=4e-3", linestyle=":" )
# plt.plot(Enu, prob_uu(0.02371, 4.239,0.004,470,Enu), label="ttt=0.02371 dm2=4.239 g2=4e-3", linestyle=":" )
# plt.plot(Enu, prob_uu(0.02371, 6.386,0.004,470,Enu), label="ttt=0.02371 dm2=6.385 g2=4e-3", linestyle=":" )

# g2scan = np.geomspace(0.01, 10.24, 10);

# for g2 in g2scan:
#   plt.plot(Enu, prob_uu(0.02371, 1.884, g2,470,Enu), label=f"g2 = {g^{2}}")
# plt.plot(Enu, prob_uu(0.02371, 1.884,0.01,470,Enu), label="ttt=0.02371 dm2=1.884 g2=")
# plt.plot(Enu, prob_uu(0.02371, 1.884,0.02,470,Enu), label="ttt=0.02371 dm2=1.884 g2=")
# plt.plot(Enu, prob_uu(0.02371, 1.884,0.04,470,Enu), label="ttt=0.02371 dm2=1.884 g2=")
# plt.plot(Enu, prob_uu(0.02371, 1.884,0.08,470,Enu), label="ttt=0.02371 dm2=1.884 g2=")
# plt.plot(Enu, prob_uu(0.02371, 1.884,0.16,470,Enu), label="ttt=0.02371 dm2=1.884 g2=")
# plt.plot(Enu, prob_uu(0.02371, 1.884,0.32,470,Enu), label="ttt=0.02371 dm2=1.884 g2=")
# plt.plot(Enu, prob_uu(0.02371, 1.884,0.64,470,Enu), label="ttt=0.02371 dm2=1.884 g2=")
# plt.plot(Enu, prob_uu(0.02371, 1.884,1.28,470,Enu), label="ttt=0.02371 dm2=1.884 g2=")
# plt.plot(Enu, prob_uu(0.02371, 1.884,2.56,470,Enu), label="ttt=0.02371 dm2=1.884 g2=")
# plt.plot(Enu, prob_uu(0.02371, 1.884,5.12,470,Enu), label="ttt=0.02371 dm2=1.884 g2=")
# fig, ax = plt.subplots(figsize=(8, 5))
# tosc_vanilla = ax.bar(Enu, prob_vanilla, label="TOsc vanilla")
# tosc_vanilla = ax.bar(Enu, prob_vanilla, width=100,align='edge', label="TOsc vanilla")
prob_oscillaion_null = np.array([1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1])
prob_oscillaion_icecube = np.array([0.826768,0.826767,0.826578,0.827041,0.830103,0.813621,0.842248,0.837922,0.797523,0.79227,0.821508,0.857605,0.8823,0.890548,0.884669,0.869338,0.849043,0.827198,0.806073,0.786998,0.770632,0.75719,0.746618,0.738708,0.733178,0.729725])
plt.plot(Enu, prob_uu_redo_negative(0.00, 0, 0, 470, Enu), label="(null osc)")
plt.plot(Enu, prob_uu_redo_negative(0.7, 7.3, 0, 470, Enu), label="ttt=0.7 dm2=7.3 g2=0 (vanilla positive)")
plt.plot(Enu, prob_uu_redo_negative(0.33, 6.7, 2.5*np.pi, 470, Enu), label="ttt=0.33 dm2=6.7 g2=2.5pi (IceCube 2022)")
plt.plot(Enu, prob_oscillaion_null, label="TOsc (null osc)", linestyle=":")
plt.plot(Enu, prob_oscillaion, label="TOsc ttt=0.7 dm2=7.3 g2=0 (vanilla positive)", linestyle=":")
plt.plot(Enu, prob_oscillaion_icecube, label="TOsc ttt=0.33 dm2=6.7 g2=2.5pi (IceCube 2022)", linestyle=":")
# plt.plot(Enu, prob_uu_redo(0.7, 7.3, 0, 470, Enu), label="ttt=0.7 dm2=7.3 g2=0 (vanilla positive)", linestyle="solid")
# plt.plot(Enu, prob_uu_redo_negative(0.7, 7.3, 0, 470, Enu), label="ttt=0.7 dm2=7.3 g2=0 (standalone vanilla)")
# plt.plot(Enu, prob_oscillaion, label="TOsc Prob Print", linestyle=":")
# plt.stairs(prob_vanilla, Enu, label='TOsc vanilla')
# plt.plot(Enu, prob_uu_redo(0.7, 7.3, 2.5*np.pi, 470, Enu), label="ttt=0.7 dm2=7.3 g2=2.5pi (decay positive)", linestyle="solid")
# plt.plot(Enu, prob_uu_redo_negative(0.7, 7.3, 2.5*np.pi, 470, Enu), label="ttt=0.7 dm2=7.3 g2=2.5pi (decay negative)", linestyle="dotted")
# plt.plot(Enu, prob_vanilla_78_102, label="TOsc Implementation", linestyle=":")
# plt.bar(Enu, prob_vanilla_78_102, width=100, align='edge', color="green", label='TOsc vanilla', alpha=0.67)
# plt.bar(Enu, prob_avg, width=100, align='edge', color="green", label='TOsc vanilla', alpha=0.67)
# plt.stairs(prob_vanilla_52_76, enu, label='tosc numufc (ncnumu prob)', linestyle="dashed")
# plt.stairs(prob_vanilla_52_76, enu,label='tosc numufc (ncnumu prob)', linestyle="dashed")
# plt.stairs(prob_vanilla_52_76_ncprob1, enu, label='tosc numufc (ncnumu prob 1)', linestyle="dashed")
# plt.stairs(prob_vanilla_52_76_ncprob0, enu, label='tosc numufc (ncnumu prob 0)', linestyle="dashed")

# plt.stairs(prob_vanilla_78_102, enu, label='tosc numupc (ncnumu prob)', linestyle="dotted")
# plt.stairs(prob_vanilla_78_102_ncprob1, enu, label='tosc numupc (ncnumu prob 1)', linestyle="dotted")
# plt.stairs(prob_vanilla_78_102_ncprob0, enu, label='tosc numupc (ncnumu prob 0)', linestyle="dotted")


# plt.bar(Enu, prob_vanilla_52_76_ncprob0, width=100, align='edge', color="green", label='TOsc vanilla', alpha=0.67)


plt.xlabel('Energy (MeV)')
plt.ylabel('Probability')
# ax.set_title('Probability Study')
# ax.legend()
plt.legend(loc='lower right')
# plt.axis([40, 160, 0, 0.03])
plt.grid(True)
plt.show();
