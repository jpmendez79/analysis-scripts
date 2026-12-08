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
  x = ((1+np.sqrt(1-sin2_2theta_uu))/2)
  Delta = 1.267*dm2*L/E
  cos_2Delta = np.cos(2*1.267*dm2*L/E)
  Lambda =  (1.267*dm2*g2*L/(8*np.pi*E))
  return 1-2*x*(1-np.exp(-1*Lambda)*cos_2Delta)+x*x*(1-2*np.exp(-1*Lambda)*cos_2Delta+np.exp(-2*Lambda))


    # return 1 - 2*(( 1 + np.sqrt(1-sin2_2theta_uu) )/2)*(1 - np.exp(-1.267*g2*dm2*L/(8*np.pi*E)) * np.cos(2*1.267 * dm2 * L / E)) + (( 1 + np.sqrt(1-sin2_2theta_uu) )/2)*(( 1 + np.sqrt(1-sin2_2theta_uu) )/2)*(1 - 2*np.exp(-1.267*g2*dm2*L/(8*np.pi*E)) * np.cos(2*1.267 * dm2 * L / E) +np.exp(-2*1.267*g2*dm2*L/(8*np.pi*E)))

def simple_uu(sin2_2theta_uu, dm2, g2, E):
    fudge = 1000
    return 1-((1+np.sqrt(1-sin2_2theta_uu)))*(1-np.exp(-1*fudge*g2*dm2/(8*np.pi*E))*np.cos(2*fudge*dm2/E)) + 0.25*(((1+np.sqrt(1-sin2_2theta_uu)))**2)*(1-2*np.exp(-1*fudge*g2*dm2/(8*np.pi*E))*np.cos(2*fudge*dm2/E)+np.exp(-2*fudge*g2*dm2/(8*np.pi*E)))

Enu = np.arange(100, 2500, 1)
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
plt.plot(Enu, prob_uu(0.003349654392, 3.349654392, 0,374, Enu), label='Vanilla')
plt.plot(Enu, prob_uu(0.00334960238308373, 3.349654392, 0.00607503045750174, 374, Enu), label='Fit')
plt.plot(Enu, prob_uu(0.003349654392, 3.349654392,   0.005011872336, 374, Enu), label='Truth')
# plt.plot(Enu, prob_uu(0.3, 5.3, 4*np.pi, 374, Enu), label='g2=4pi')

plt.xlabel('Energy (MeV)')
plt.ylabel('Probability')
plt.title('Disappearance Probability')
plt.legend()

# plt.axis([40, 160, 0, 0.03])
# plt.grid(True)
plt.show()
