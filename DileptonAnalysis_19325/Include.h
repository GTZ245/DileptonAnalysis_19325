using namespace std;
//alpha is charge here
float sdphi_recal(float emcdphi, float mom, float alpha, short sect, short arm, float zed) 
{
double c0[3]={0}, c0s[3]={0}; 
double c1[3]={0}, c1s[3]={0}; 
double c2[3]={0}, c2s[3]={0}; 

Double_t dphi_p0_p0mean_ps[8] = { 0.00245465, 0.00318519, 0.00312311, 0.004798, -0.00106938, -0.0010324, -0.000291775, 0.00107456};
Double_t dphi_p0_p1mean_ps[8] = { -5.13986e-06, 8.13832e-06, 4.91032e-06, 1.12349e-05, 5.59742e-07, -6.33186e-06, -9.93296e-06, -8.39699e-06};
Double_t dphi_p0_p2mean_ps[8] = { -4.19339e-07, -4.32353e-07, -3.67798e-07, -3.09871e-07, -4.29005e-07, -1.37527e-07, -2.92346e-07, -5.58899e-07};
Double_t dphi_p0_p0mean_el[8] = { -0.00218141, -0.000911104, -0.000129936, 0.0013941, -0.00590412, -0.00362232, -0.00389865, -0.00209181};
Double_t dphi_p0_p1mean_el[8] = { 6.92803e-06, 1.089e-05, 9.42417e-06, 1.18276e-05, 9.34245e-06, -3.1564e-06, -1.33877e-05, -1.82516e-05};
Double_t dphi_p0_p2mean_el[8] = { 5.59516e-07, 1.3143e-07, 3.65773e-07, 4.63625e-07, 4.43216e-07, 8.13989e-08, 2.62257e-07, 3.58281e-07};
Double_t dphi_p0_p0sigma_ps[8] = { 0.00238879, 0.00226275, 0.00240585, 0.00228975, 0.00237269, 0.00223157, 0.00250925, 0.00190316};
Double_t dphi_p0_p1sigma_ps[8] = { 1.1957e-06, 1.62575e-07, 1.08303e-06, -2.11365e-06, -6.18518e-06, -3.23846e-06, -1.4457e-06, -3.141e-06};
Double_t dphi_p0_p2sigma_ps[8] = { -4.54957e-08, 7.07278e-08, -9.24585e-08, -4.72517e-08, -3.9439e-08, -3.30284e-08, 7.19197e-09, 2.06393e-07};
Double_t dphi_p0_p0sigma_el[8] = { 0.00271687, 0.00314982, 0.0021129, 0.00183416, 0.00304606, 0.00179188, 0.00260296, 0.00219015};
Double_t dphi_p0_p1sigma_el[8] = { -1.06677e-05, -1.72213e-06, 2.34522e-06, 2.28458e-06, -1.95877e-06, 4.02812e-06, -3.35876e-06, 1.55351e-05};
Double_t dphi_p0_p2sigma_el[8] = { -1.68129e-07, -1.00464e-06, -1.5516e-08, 4.12117e-07, -5.90131e-07, 1.08674e-07, -1.96864e-07, -2.64345e-07};

Double_t dphi_p1_p0mean_ps[8] = { 0.0029981, 0.00355412, 0.000672577, 0.000395708, -7.64169e-05, 0.000783204, 0.000567061, 0.0014504};
Double_t dphi_p1_p1mean_ps[8] = { 1.21311e-05, -8.55433e-06, 3.49511e-06, -3.5847e-06, 1.0237e-05, 7.49529e-06, -1.3495e-06, -1.83514e-05};
Double_t dphi_p1_p2mean_ps[8] = { 4.23165e-07, 3.49594e-07, 3.06517e-07, 2.79515e-07, 3.89244e-07, -1.88408e-07, 1.30009e-07, 7.50267e-07};
Double_t dphi_p1_p0mean_el[8] = { -0.00198384, -0.0025759, -0.00129408, -0.00104316, 0.00087327, -0.00224842, -0.000776376, -0.000197997};
Double_t dphi_p1_p1mean_el[8] = { -8.75656e-06, -9.63015e-06, -2.98748e-06, -6.49147e-06, 7.52193e-07, 1.93759e-06, 7.20167e-06, 8.27447e-07};
Double_t dphi_p1_p2mean_el[8] = { -6.8391e-07, -4.18667e-09, -2.19268e-07, -3.98383e-07, -4.1319e-07, 1.12806e-07, -2.17891e-07, -4.50024e-07};
Double_t dphi_p1_p0sigma_ps[8] = { -0.000687993, -0.000593673, -0.00100124, -0.000734778, -0.000859099, -0.000286877, -0.00105581, 4.85587e-06};
Double_t dphi_p1_p1sigma_ps[8] = { -4.09596e-06, 7.41254e-07, -1.59551e-06, 1.44819e-06, 5.58455e-06, 4.86921e-06, 2.648e-06, 5.04451e-06};
Double_t dphi_p1_p2sigma_ps[8] = { -8.97705e-08, -1.81425e-07, 1.4605e-08, 5.24272e-08, 1.66131e-08, -1.34237e-08, 1.95467e-08, -4.96686e-07};
Double_t dphi_p1_p0sigma_el[8] = { -0.00105936, -0.00183241, -0.000790118, 1.41955e-05, -0.00102782, 0.000580201, -0.000803841, -0.00012505};
Double_t dphi_p1_p1sigma_el[8] = { 1.85955e-05, 3.21987e-06, -2.75723e-06, -2.0765e-06, -4.71719e-06, -1.99198e-06, 3.82781e-06, -2.31321e-05};
Double_t dphi_p1_p2sigma_el[8] = { -2.12899e-09, 1.76988e-06, -8.35344e-08, -9.12721e-07, 5.09043e-07, -3.01617e-07, 8.98763e-08, 2.17124e-07};

Double_t dphi_p2_p0mean_ps[8] = { 0.000302756, 0.000213984, 0.000319611, 0.000543652, 0.000538773, 0.00030014, 0.000502233, 0.000156887};
Double_t dphi_p2_p1mean_ps[8] = { -7.05654e-06, 1.00438e-06, -2.64971e-06, 1.37091e-07, -2.14291e-06, -2.2036e-06, 1.88257e-07, 7.953e-06};
Double_t dphi_p2_p2mean_ps[8] = { -3.13939e-07, -2.67538e-07, -2.48643e-07, -2.71477e-07, -2.33573e-07, -5.59152e-08, -2.03632e-07, -4.84881e-07};
Double_t dphi_p2_p0mean_el[8] = { -0.000531368, -0.000449359, -0.000223877, -0.000180476, -0.000618824, 9.48777e-05, -0.000299062, -0.000594051};
Double_t dphi_p2_p1mean_el[8] = { 4.50434e-06, 4.42405e-06, 2.80926e-06, 3.60754e-06, -6.59898e-07, 2.03359e-07, -1.98394e-06, 3.73645e-06};
Double_t dphi_p2_p2mean_el[8] = { 4.03968e-07, 1.65169e-07, 2.13837e-07, 3.06409e-07, 2.52485e-07, 9.45818e-08, 2.06907e-07, 3.09918e-07};
Double_t dphi_p2_p0sigma_ps[8] = { 0.000515937, 0.000569534, 0.000643036, 0.000640951, 0.00056807, 0.000416176, 0.000630046, 0.000301223};
Double_t dphi_p2_p1sigma_ps[8] = { 2.4983e-06, -8.14751e-07, 1.2575e-06, 1.22363e-06, -1.57237e-06, -1.36508e-06, -7.02673e-07, -2.55322e-06};
Double_t dphi_p2_p2sigma_ps[8] = { 1.05963e-07, 1.21704e-07, 5.45272e-08, 1.49704e-08, 5.3129e-08, 5.74435e-08, 2.89194e-08, 2.49884e-07};
Double_t dphi_p2_p0sigma_el[8] = { 0.000546958, 0.000927962, 0.000588679, 0.000261777, 0.000476406, 0.000237122, 0.000477652, 0.000315391};
Double_t dphi_p2_p1sigma_el[8] = { -5.74108e-06, -5.58899e-07, 2.60627e-07, 1.2e-06, 1.73417e-06, 6.88334e-07, -6.64284e-07, 6.95476e-06};
Double_t dphi_p2_p2sigma_el[8] = { 1.0167e-07, -5.67286e-07, 8.12555e-08, 4.11717e-07, 3.93014e-08, 1.4466e-07, 7.60889e-08, 5.5789e-08};

if(alpha>0)
{
    
    //p0
    if(sect==0&&arm==0) { c0[0] = dphi_p0_p0mean_ps[0]; c0[1] = dphi_p1_p0mean_ps[0]; c0[2] = dphi_p2_p0mean_ps[0]; }
    else if(sect==1&&arm==0) { c0[0] = dphi_p0_p0mean_ps[1]; c0[1] = dphi_p1_p0mean_ps[1]; c0[2] = dphi_p2_p0mean_ps[1]; }
    else if(sect==2&&arm==0) { c0[0] = dphi_p0_p0mean_ps[2]; c0[1] = dphi_p1_p0mean_ps[2]; c0[2] = dphi_p2_p0mean_ps[2]; }
    else if(sect==3&&arm==0) { c0[0] = dphi_p0_p0mean_ps[3]; c0[1] = dphi_p1_p0mean_ps[3]; c0[2] = dphi_p2_p0mean_ps[3]; }
    else if(sect==0&&arm==1) { c0[0] = dphi_p0_p0mean_ps[4]; c0[1] = dphi_p1_p0mean_ps[4]; c0[2] = dphi_p2_p0mean_ps[4]; }
    else if(sect==1&&arm==1) { c0[0] = dphi_p0_p0mean_ps[5]; c0[1] = dphi_p1_p0mean_ps[5]; c0[2] = dphi_p2_p0mean_ps[5]; }
    else if(sect==2&&arm==1) { c0[0] = dphi_p0_p0mean_ps[6]; c0[1] = dphi_p1_p0mean_ps[6]; c0[2] = dphi_p2_p0mean_ps[6]; }
    else if(sect==3&&arm==1) { c0[0] = dphi_p0_p0mean_ps[7]; c0[1] = dphi_p1_p0mean_ps[7]; c0[2] = dphi_p2_p0mean_ps[7]; }
    
    //p1 
    if(sect==0&&arm==0) { c1[0] = dphi_p0_p1mean_ps[0]; c1[1] = dphi_p1_p1mean_ps[0]; c1[2] = dphi_p2_p1mean_ps[0]; }
    else if(sect==1&&arm==0) { c1[0] = dphi_p0_p1mean_ps[1]; c1[1] = dphi_p1_p1mean_ps[1]; c1[2] = dphi_p2_p1mean_ps[1]; }
    else if(sect==2&&arm==0) { c1[0] = dphi_p0_p1mean_ps[2]; c1[1] = dphi_p1_p1mean_ps[2]; c1[2] = dphi_p2_p1mean_ps[2]; }
    else if(sect==3&&arm==0) { c1[0] = dphi_p0_p1mean_ps[3]; c1[1] = dphi_p1_p1mean_ps[3]; c1[2] = dphi_p2_p1mean_ps[3]; }
    else if(sect==0&&arm==1) { c1[0] = dphi_p0_p1mean_ps[4]; c1[1] = dphi_p1_p1mean_ps[4]; c1[2] = dphi_p2_p1mean_ps[4]; }
    else if(sect==1&&arm==1) { c1[0] = dphi_p0_p1mean_ps[5]; c1[1] = dphi_p1_p1mean_ps[5]; c1[2] = dphi_p2_p1mean_ps[5]; }
    else if(sect==2&&arm==1) { c1[0] = dphi_p0_p1mean_ps[6]; c1[1] = dphi_p1_p1mean_ps[6]; c1[2] = dphi_p2_p1mean_ps[6]; }
    else if(sect==3&&arm==1) { c1[0] = dphi_p0_p1mean_ps[7]; c1[1] = dphi_p1_p1mean_ps[7]; c1[2] = dphi_p2_p1mean_ps[7]; }
    //p2
    if(sect==0&&arm==0) { c2[0] = dphi_p0_p2mean_ps[0]; c2[1] = dphi_p1_p2mean_ps[0]; c2[2] = dphi_p2_p2mean_ps[0]; }
    else if(sect==1&&arm==0) { c2[0] = dphi_p0_p2mean_ps[1]; c2[1] = dphi_p1_p2mean_ps[1]; c2[2] = dphi_p2_p2mean_ps[1]; }
    else if(sect==2&&arm==0) { c2[0] = dphi_p0_p2mean_ps[2]; c2[1] = dphi_p1_p2mean_ps[2]; c2[2] = dphi_p2_p2mean_ps[2]; }
    else if(sect==3&&arm==0) { c2[0] = dphi_p0_p2mean_ps[3]; c2[1] = dphi_p1_p2mean_ps[3]; c2[2] = dphi_p2_p2mean_ps[3]; }
    else if(sect==0&&arm==1) { c2[0] = dphi_p0_p2mean_ps[4]; c2[1] = dphi_p1_p2mean_ps[4]; c2[2] = dphi_p2_p2mean_ps[4]; }
    else if(sect==1&&arm==1) { c2[0] = dphi_p0_p2mean_ps[5]; c2[1] = dphi_p1_p2mean_ps[5]; c2[2] = dphi_p2_p2mean_ps[5]; }
    else if(sect==2&&arm==1) { c2[0] = dphi_p0_p2mean_ps[6]; c2[1] = dphi_p1_p2mean_ps[6]; c2[2] = dphi_p2_p2mean_ps[6]; }
    else if(sect==3&&arm==1) { c2[0] = dphi_p0_p2mean_ps[7]; c2[1] = dphi_p1_p2mean_ps[7]; c2[2] = dphi_p2_p2mean_ps[7]; }
    //sigma p0

    if(sect==0&&arm==0){ c0s[0] = dphi_p0_p0sigma_ps[0]; c0s[1] = dphi_p1_p0sigma_ps[0]; c0s[2] = dphi_p2_p0sigma_ps[0];}
    else if(sect==1&&arm==0){ c0s[0] = dphi_p0_p0sigma_ps[1]; c0s[1] = dphi_p1_p0sigma_ps[1]; c0s[2] = dphi_p2_p0sigma_ps[1];}
    else if(sect==2&&arm==0){ c0s[0] = dphi_p0_p0sigma_ps[2]; c0s[1] = dphi_p1_p0sigma_ps[2]; c0s[2] = dphi_p2_p0sigma_ps[2];}
    else if(sect==3&&arm==0){ c0s[0] = dphi_p0_p0sigma_ps[3]; c0s[1] = dphi_p1_p0sigma_ps[3]; c0s[2] = dphi_p2_p0sigma_ps[3];}
    else if(sect==0&&arm==1){ c0s[0] = dphi_p0_p0sigma_ps[4]; c0s[1] = dphi_p1_p0sigma_ps[4]; c0s[2] = dphi_p2_p0sigma_ps[4];}
    else if(sect==1&&arm==1){ c0s[0] = dphi_p0_p0sigma_ps[5]; c0s[1] = dphi_p1_p0sigma_ps[5]; c0s[2] = dphi_p2_p0sigma_ps[5];}
    else if(sect==2&&arm==1){ c0s[0] = dphi_p0_p0sigma_ps[6]; c0s[1] = dphi_p1_p0sigma_ps[6]; c0s[2] = dphi_p2_p0sigma_ps[6];}
    else if(sect==3&&arm==1){ c0s[0] = dphi_p0_p0sigma_ps[7]; c0s[1] = dphi_p1_p0sigma_ps[7]; c0s[2] = dphi_p2_p0sigma_ps[7];}
    //sigma p1
    if(sect==0&&arm==0){ c1s[0] = dphi_p0_p1sigma_ps[0]; c1s[1] = dphi_p1_p1sigma_ps[0]; c1s[2] = dphi_p2_p1sigma_ps[0];}
    else if(sect==1&&arm==0){ c1s[0] = dphi_p0_p1sigma_ps[1]; c1s[1] = dphi_p1_p1sigma_ps[1]; c1s[2] = dphi_p2_p1sigma_ps[1];}
    else if(sect==2&&arm==0){ c1s[0] = dphi_p0_p1sigma_ps[2]; c1s[1] = dphi_p1_p1sigma_ps[2]; c1s[2] = dphi_p2_p1sigma_ps[2];}
    else if(sect==3&&arm==0){ c1s[0] = dphi_p0_p1sigma_ps[3]; c1s[1] = dphi_p1_p1sigma_ps[3]; c1s[2] = dphi_p2_p1sigma_ps[3];}
    else if(sect==0&&arm==1){ c1s[0] = dphi_p0_p1sigma_ps[4]; c1s[1] = dphi_p1_p1sigma_ps[4]; c1s[2] = dphi_p2_p1sigma_ps[4];}
    else if(sect==1&&arm==1){ c1s[0] = dphi_p0_p1sigma_ps[5]; c1s[1] = dphi_p1_p1sigma_ps[5]; c1s[2] = dphi_p2_p1sigma_ps[5];}
    else if(sect==2&&arm==1){ c1s[0] = dphi_p0_p1sigma_ps[6]; c1s[1] = dphi_p1_p1sigma_ps[6]; c1s[2] = dphi_p2_p1sigma_ps[6];}
    else if(sect==3&&arm==1){ c1s[0] = dphi_p0_p1sigma_ps[7]; c1s[1] = dphi_p1_p1sigma_ps[7]; c1s[2] = dphi_p2_p1sigma_ps[7];}
    //sigma p2
    if(sect==0&&arm==0){ c2s[0] = dphi_p0_p2sigma_ps[0]; c2s[1] = dphi_p1_p2sigma_ps[0]; c2s[2] = dphi_p2_p2sigma_ps[0];}
    else if(sect==1&&arm==0){ c2s[0] = dphi_p0_p2sigma_ps[1]; c2s[1] = dphi_p1_p2sigma_ps[1]; c2s[2] = dphi_p2_p2sigma_ps[1];}
    else if(sect==2&&arm==0){ c2s[0] = dphi_p0_p2sigma_ps[2]; c2s[1] = dphi_p1_p2sigma_ps[2]; c2s[2] = dphi_p2_p2sigma_ps[2];}
    else if(sect==3&&arm==0){ c2s[0] = dphi_p0_p2sigma_ps[3]; c2s[1] = dphi_p1_p2sigma_ps[3]; c2s[2] = dphi_p2_p2sigma_ps[3];}
    else if(sect==0&&arm==1){ c2s[0] = dphi_p0_p2sigma_ps[4]; c2s[1] = dphi_p1_p2sigma_ps[4]; c2s[2] = dphi_p2_p2sigma_ps[4];}
    else if(sect==1&&arm==1){ c2s[0] = dphi_p0_p2sigma_ps[5]; c2s[1] = dphi_p1_p2sigma_ps[5]; c2s[2] = dphi_p2_p2sigma_ps[5];}
    else if(sect==2&&arm==1){ c2s[0] = dphi_p0_p2sigma_ps[6]; c2s[1] = dphi_p1_p2sigma_ps[6]; c2s[2] = dphi_p2_p2sigma_ps[6];}
    else if(sect==3&&arm==1){ c2s[0] = dphi_p0_p2sigma_ps[7]; c2s[1] = dphi_p1_p2sigma_ps[7]; c2s[2] = dphi_p2_p2sigma_ps[7];}
    
    }

else if(alpha<0)
{
    //p0
    if(sect==0&&arm==0) { c0[0] = dphi_p0_p0mean_el[0]; c0[1] = dphi_p1_p0mean_el[0]; c0[2] = dphi_p2_p0mean_el[0]; }
    else if(sect==1&&arm==0) { c0[0] = dphi_p0_p0mean_el[1]; c0[1] = dphi_p1_p0mean_el[1]; c0[2] = dphi_p2_p0mean_el[1]; }
    else if(sect==2&&arm==0) { c0[0] = dphi_p0_p0mean_el[2]; c0[1] = dphi_p1_p0mean_el[2]; c0[2] = dphi_p2_p0mean_el[2]; }
    else if(sect==3&&arm==0) { c0[0] = dphi_p0_p0mean_el[3]; c0[1] = dphi_p1_p0mean_el[3]; c0[2] = dphi_p2_p0mean_el[3]; }
    else if(sect==0&&arm==1) { c0[0] = dphi_p0_p0mean_el[4]; c0[1] = dphi_p1_p0mean_el[4]; c0[2] = dphi_p2_p0mean_el[4]; }
    else if(sect==1&&arm==1) { c0[0] = dphi_p0_p0mean_el[5]; c0[1] = dphi_p1_p0mean_el[5]; c0[2] = dphi_p2_p0mean_el[5]; }
    else if(sect==2&&arm==1) { c0[0] = dphi_p0_p0mean_el[6]; c0[1] = dphi_p1_p0mean_el[6]; c0[2] = dphi_p2_p0mean_el[6]; }
    else if(sect==3&&arm==1) { c0[0] = dphi_p0_p0mean_el[7]; c0[1] = dphi_p1_p0mean_el[7]; c0[2] = dphi_p2_p0mean_el[7]; }
    //p1
    if(sect==0&&arm==0) { c1[0] = dphi_p0_p1mean_el[0]; c1[1] = dphi_p1_p1mean_el[0]; c1[2] = dphi_p2_p1mean_el[0]; }
    else if(sect==1&&arm==0) { c1[0] = dphi_p0_p1mean_el[1]; c1[1] = dphi_p1_p1mean_el[1]; c1[2] = dphi_p2_p1mean_el[1]; }
    else if(sect==2&&arm==0) { c1[0] = dphi_p0_p1mean_el[2]; c1[1] = dphi_p1_p1mean_el[2]; c1[2] = dphi_p2_p1mean_el[2]; }
    else if(sect==3&&arm==0) { c1[0] = dphi_p0_p1mean_el[3]; c1[1] = dphi_p1_p1mean_el[3]; c1[2] = dphi_p2_p1mean_el[3]; }
    else if(sect==0&&arm==1) { c1[0] = dphi_p0_p1mean_el[4]; c1[1] = dphi_p1_p1mean_el[4]; c1[2] = dphi_p2_p1mean_el[4]; }
    else if(sect==1&&arm==1) { c1[0] = dphi_p0_p1mean_el[5]; c1[1] = dphi_p1_p1mean_el[5]; c1[2] = dphi_p2_p1mean_el[5]; }
    else if(sect==2&&arm==1) { c1[0] = dphi_p0_p1mean_el[6]; c1[1] = dphi_p1_p1mean_el[6]; c1[2] = dphi_p2_p1mean_el[6]; }
    else if(sect==3&&arm==1) { c1[0] = dphi_p0_p1mean_el[7]; c1[1] = dphi_p1_p1mean_el[7]; c1[2] = dphi_p2_p1mean_el[7]; }
    //p2
    if(sect==0&&arm==0) { c2[0] = dphi_p0_p2mean_el[0]; c2[1] = dphi_p1_p2mean_el[0]; c2[2] = dphi_p2_p2mean_el[0]; }
    else if(sect==1&&arm==0) { c2[0] = dphi_p0_p2mean_el[1]; c2[1] = dphi_p1_p2mean_el[1]; c2[2] = dphi_p2_p2mean_el[1]; }
    else if(sect==2&&arm==0) { c2[0] = dphi_p0_p2mean_el[2]; c2[1] = dphi_p1_p2mean_el[2]; c2[2] = dphi_p2_p2mean_el[2]; }
    else if(sect==3&&arm==0) { c2[0] = dphi_p0_p2mean_el[3]; c2[1] = dphi_p1_p2mean_el[3]; c2[2] = dphi_p2_p2mean_el[3]; }
    else if(sect==0&&arm==1) { c2[0] = dphi_p0_p2mean_el[4]; c2[1] = dphi_p1_p2mean_el[4]; c2[2] = dphi_p2_p2mean_el[4]; }
    else if(sect==1&&arm==1) { c2[0] = dphi_p0_p2mean_el[5]; c2[1] = dphi_p1_p2mean_el[5]; c2[2] = dphi_p2_p2mean_el[5]; }
    else if(sect==2&&arm==1) { c2[0] = dphi_p0_p2mean_el[6]; c2[1] = dphi_p1_p2mean_el[6]; c2[2] = dphi_p2_p2mean_el[6]; }
    else if(sect==3&&arm==1) { c2[0] = dphi_p0_p2mean_el[7]; c2[1] = dphi_p1_p2mean_el[7]; c2[2] = dphi_p2_p2mean_el[7]; }
    //sigma p0
    if(sect==0&&arm==0){ c0s[0] = dphi_p0_p0sigma_el[0]; c0s[1] = dphi_p1_p0sigma_el[0]; c0s[2] = dphi_p2_p0sigma_el[0];}
    else if(sect==1&&arm==0){ c0s[0] = dphi_p0_p0sigma_el[1]; c0s[1] = dphi_p1_p0sigma_el[1]; c0s[2] = dphi_p2_p0sigma_el[1];}
    else if(sect==2&&arm==0){ c0s[0] = dphi_p0_p0sigma_el[2]; c0s[1] = dphi_p1_p0sigma_el[2]; c0s[2] = dphi_p2_p0sigma_el[2];}
    else if(sect==3&&arm==0){ c0s[0] = dphi_p0_p0sigma_el[3]; c0s[1] = dphi_p1_p0sigma_el[3]; c0s[2] = dphi_p2_p0sigma_el[3];}
    else if(sect==0&&arm==1){ c0s[0] = dphi_p0_p0sigma_el[4]; c0s[1] = dphi_p1_p0sigma_el[4]; c0s[2] = dphi_p2_p0sigma_el[4];}
    else if(sect==1&&arm==1){ c0s[0] = dphi_p0_p0sigma_el[5]; c0s[1] = dphi_p1_p0sigma_el[5]; c0s[2] = dphi_p2_p0sigma_el[5];}
    else if(sect==2&&arm==1){ c0s[0] = dphi_p0_p0sigma_el[6]; c0s[1] = dphi_p1_p0sigma_el[6]; c0s[2] = dphi_p2_p0sigma_el[6];}
    else if(sect==3&&arm==1){ c0s[0] = dphi_p0_p0sigma_el[7]; c0s[1] = dphi_p1_p0sigma_el[7]; c0s[2] = dphi_p2_p0sigma_el[7];}
    //sigma p1
    if(sect==0&&arm==0){ c1s[0] = dphi_p0_p1sigma_el[0]; c1s[1] = dphi_p1_p1sigma_el[0]; c1s[2] = dphi_p2_p1sigma_el[0];}
    else if(sect==1&&arm==0){ c1s[0] = dphi_p0_p1sigma_el[1]; c1s[1] = dphi_p1_p1sigma_el[1]; c1s[2] = dphi_p2_p1sigma_el[1];}
    else if(sect==2&&arm==0){ c1s[0] = dphi_p0_p1sigma_el[2]; c1s[1] = dphi_p1_p1sigma_el[2]; c1s[2] = dphi_p2_p1sigma_el[2];}
    else if(sect==3&&arm==0){ c1s[0] = dphi_p0_p1sigma_el[3]; c1s[1] = dphi_p1_p1sigma_el[3]; c1s[2] = dphi_p2_p1sigma_el[3];}
    else if(sect==0&&arm==1){ c1s[0] = dphi_p0_p1sigma_el[4]; c1s[1] = dphi_p1_p1sigma_el[4]; c1s[2] = dphi_p2_p1sigma_el[4];}
    else if(sect==1&&arm==1){ c1s[0] = dphi_p0_p1sigma_el[5]; c1s[1] = dphi_p1_p1sigma_el[5]; c1s[2] = dphi_p2_p1sigma_el[5];}
    else if(sect==2&&arm==1){ c1s[0] = dphi_p0_p1sigma_el[6]; c1s[1] = dphi_p1_p1sigma_el[6]; c1s[2] = dphi_p2_p1sigma_el[6];}
    else if(sect==3&&arm==1){ c1s[0] = dphi_p0_p1sigma_el[7]; c1s[1] = dphi_p1_p1sigma_el[7]; c1s[2] = dphi_p2_p1sigma_el[7];}
    //sigma p2
    if(sect==0&&arm==0){ c2s[0] = dphi_p0_p2sigma_el[0]; c2s[1] = dphi_p1_p2sigma_el[0]; c2s[2] = dphi_p2_p2sigma_el[0];}
    else if(sect==1&&arm==0){ c2s[0] = dphi_p0_p2sigma_el[1]; c2s[1] = dphi_p1_p2sigma_el[1]; c2s[2] = dphi_p2_p2sigma_el[1];}
    else if(sect==2&&arm==0){ c2s[0] = dphi_p0_p2sigma_el[2]; c2s[1] = dphi_p1_p2sigma_el[2]; c2s[2] = dphi_p2_p2sigma_el[2];}
    else if(sect==3&&arm==0){ c2s[0] = dphi_p0_p2sigma_el[3]; c2s[1] = dphi_p1_p2sigma_el[3]; c2s[2] = dphi_p2_p2sigma_el[3];}
    else if(sect==0&&arm==1){ c2s[0] = dphi_p0_p2sigma_el[4]; c2s[1] = dphi_p1_p2sigma_el[4]; c2s[2] = dphi_p2_p2sigma_el[4];}
    else if(sect==1&&arm==1){ c2s[0] = dphi_p0_p2sigma_el[5]; c2s[1] = dphi_p1_p2sigma_el[5]; c2s[2] = dphi_p2_p2sigma_el[5];}
    else if(sect==2&&arm==1){ c2s[0] = dphi_p0_p2sigma_el[6]; c2s[1] = dphi_p1_p2sigma_el[6]; c2s[2] = dphi_p2_p2sigma_el[6];}
    else if(sect==3&&arm==1){ c2s[0] = dphi_p0_p2sigma_el[7]; c2s[1] = dphi_p1_p2sigma_el[7]; c2s[2] = dphi_p2_p2sigma_el[7];}
    
}

double p0_mean=0, p1_mean=0, p2_mean=0, offset=0;
double p0_sigma=0, p1_sigma=0, p2_sigma=0, sigma=1;

p0_mean = c0[0]+ c0[1]/mom + c0[2]/mom/mom;
p1_mean = c1[0]+ c1[1]/mom + c1[2]/mom/mom;
p2_mean = c2[0]+ c2[1]/mom + c2[2]/mom/mom;
offset  = p0_mean + p1_mean*zed + p2_mean*zed*zed;

p0_sigma = c0s[0]+ c0s[1]/mom + c0s[2]/mom/mom;
p1_sigma = c1s[0]+ c1s[1]/mom + c1s[2]/mom/mom;
p2_sigma = c2s[0]+ c2s[1]/mom + c2s[2]/mom/mom;
sigma    = p0_sigma + p1_sigma*zed + p2_sigma*zed*zed;

return (emcdphi - offset) / sigma;

}

float sdze_recal(float emcdze, float mom, float alpha, short sect, short arm, float beta) 
{
double c0[3]={0}, c0s[3]={0}; 
double c1[3]={0}, c1s[3]={0}; 
double c2[3]={0}, c2s[3]={0}; 

Double_t dze_p0_p0mean_ps[8] = { -1.75419, -2.58949, 6.89388, 7.83818, 3.39728, 5.09914, 5.50063, 8.83242};
Double_t dze_p0_p1mean_ps[8] = { 0.58692, 1.58011, -4.54207, -4.96345, -2.01841, -3.11791, -3.48781, -5.36883};
Double_t dze_p0_p2mean_ps[8] = { 8.42268e-11, 8.75119e-09, 8.75119e-09, 8.75119e-09, 8.75119e-09, 8.75119e-09, 8.75119e-09, 8.75119e-09};
Double_t dze_p0_p0mean_el[8] = { -2.42109, -3.62129, 7.26116, 8.85742, 4.85662, 4.52269, 7.15468, 8.20133};
Double_t dze_p0_p1mean_el[8] = { 1.03161, 2.24753, -4.80301, -5.65803, -2.97389, -2.78542, -4.52807, -4.85718};
Double_t dze_p0_p2mean_el[8] = { 9.58876e-11, 8.75119e-09, 8.75119e-09, 8.75119e-09, 8.75119e-09, 8.75119e-09, 8.75119e-09, 8.75119e-09};
Double_t dze_p0_p0sigma_ps[8] = { 11.909, 15.2735, 12.7189, 3.27977, 17.9249, 16.2645, 17.7084, 15.771};
Double_t dze_p0_p1sigma_ps[8] = { -12.8618, -17.7121, -13.9766, -1.44885, -20.7001, -18.8096, -20.7024, -19.0291};
Double_t dze_p0_p2sigma_ps[8] = { 4.12423, 5.84223, 4.47927, 0.412363, 6.6477, 6.05544, 6.75908, 6.42799};
Double_t dze_p0_p0sigma_el[8] = { 16.6147, 9.56119, 12.1393, 5.50924, 13.1949, 5.23148, 14.192, 15.2306};
Double_t dze_p0_p1sigma_el[8] = { -18.8589, -10.6696, -13.0055, -3.91003, -14.3243, -3.80751, -16.1071, -18.51};
Double_t dze_p0_p2sigma_el[8] = { 6.01011, 3.64386, 4.10863, 1.0859, 4.53861, 1.04926, 5.24033, 6.35281};


Double_t dze_p1_p0mean_ps[8] = { -4.46891, -5.15087, -2.2321, -0.884288, -2.15101, -3.83576, -1.42555, -3.82855};
Double_t dze_p1_p1mean_ps[8] = { 2.85544, 3.20608, 1.3389, 0.454466, 1.38858, 2.35756, 0.800334, 2.34995};
Double_t dze_p1_p2mean_ps[8] = { -2.5741e-11, 5.41985e-09, 5.41985e-09, 5.41985e-09, 5.41985e-09, 5.41985e-09, 5.41985e-09, 5.41985e-09};
Double_t dze_p1_p0mean_el[8] = { -5.74614, -4.74645, -3.69224, -3.49552, -2.82969, -2.16411, -2.64905, -1.78759};
Double_t dze_p1_p1mean_el[8] = { 3.64607, 2.94064, 2.34497, 2.29118, 1.67129, 1.27982, 1.66362, 1.03762};
Double_t dze_p1_p2mean_el[8] = { 3.82694e-13, 5.41985e-09, 5.41985e-09, 5.41985e-09, 5.41985e-09, 5.41985e-09, 5.41985e-09, 5.41985e-09};
Double_t dze_p1_p0sigma_ps[8] = { -7.04136, -10.4332, -9.10033, 3.33109, -12.4515, -14.3911, -14.8137, -17.5243};
Double_t dze_p1_p1sigma_ps[8] = { 8.64415, 14.02, 11.5023, -4.60995, 15.5431, 18.5652, 18.7508, 23.8305};
Double_t dze_p1_p2sigma_ps[8] = { -2.71144, -4.74349, -3.7078, 1.42643, -4.94252, -5.96156, -6.04489, -8.09072};
Double_t dze_p1_p0sigma_el[8] = { -7.94277, -4.14041, -10.7717, 0.478829, -12.4735, -0.759043, -9.81236, -11.128};
Double_t dze_p1_p1sigma_el[8] = { 9.67894, 6.03977, 13.257, -1.48608, 15.2087, 0.469661, 12.4889, 14.8582};
Double_t dze_p1_p2sigma_el[8] = { -2.94833, -2.14657, -4.15583, 0.59716, -4.72995, -0.0636897, -4.05271, -5.00843};


Double_t dze_p2_p0mean_ps[8] = { -0.0916151, 0.16981, 0.102877, -0.673302, -0.350932, 0.23554, -0.301414, 0.39516};
Double_t dze_p2_p1mean_ps[8] = { 0.0288455, -0.137903, -0.0825065, 0.423472, 0.209865, -0.131355, 0.203577, -0.254637};
Double_t dze_p2_p2mean_ps[8] = { -2.29249e-11, 1.93902e-09, 1.93902e-09, 1.93902e-09, 1.93902e-09, 1.93902e-09, 1.93902e-09, 1.93902e-09};
Double_t dze_p2_p0mean_el[8] = { -0.410548, -0.48739, 0.0943437, 0.235558, 0.446993, 0.203685, 0.365564, 0.0116046};
Double_t dze_p2_p1mean_el[8] = { 0.217482, 0.290649, -0.0877781, -0.18364, -0.267313, -0.117795, -0.225877, 0.0158144};
Double_t dze_p2_p2mean_el[8] = { -1.02603e-11, 1.93902e-09, 1.93902e-09, 1.93902e-09, 1.93902e-09, 1.93902e-09, 1.93902e-09, 1.93902e-09};
Double_t dze_p2_p0sigma_ps[8] = { 2.47395, 1.75333, 1.90758, -1.55426, 2.19294, 3.60386, 3.12138, 4.34201};
Double_t dze_p2_p1sigma_ps[8] = { -2.857, -2.1224, -2.17986, 2.32695, -2.4803, -4.38034, -3.58518, -5.71872};
Double_t dze_p2_p2sigma_ps[8] = { 0.902798, 0.732895, 0.70043, -0.731218, 0.786211, 1.39767, 1.12017, 1.95149};
Double_t dze_p2_p0sigma_el[8] = { 1.49156, 1.13428, 2.84954, -0.612813, 3.73375, 0.318444, 2.53312, 1.84957};
Double_t dze_p2_p1sigma_el[8] = { -1.57274, -1.42555, -3.29624, 1.18575, -4.3637, -0.175453, -3.02565, -2.1497};
Double_t dze_p2_p2sigma_el[8] = { 0.466072, 0.512209, 1.0258, -0.408824, 1.35126, 0.0679637, 0.982938, 0.700557};

if(alpha>0)
{
    
    //p0
    if(sect==0&&arm==0) { c0[0] = dze_p0_p0mean_ps[0]; c0[1] = dze_p1_p0mean_ps[0]; c0[2] = dze_p2_p0mean_ps[0]; }
    else if(sect==1&&arm==0) { c0[0] = dze_p0_p0mean_ps[1]; c0[1] = dze_p1_p0mean_ps[1]; c0[2] = dze_p2_p0mean_ps[1]; }
    else if(sect==2&&arm==0) { c0[0] = dze_p0_p0mean_ps[2]; c0[1] = dze_p1_p0mean_ps[2]; c0[2] = dze_p2_p0mean_ps[2]; }
    else if(sect==3&&arm==0) { c0[0] = dze_p0_p0mean_ps[3]; c0[1] = dze_p1_p0mean_ps[3]; c0[2] = dze_p2_p0mean_ps[3]; }
    else if(sect==0&&arm==1) { c0[0] = dze_p0_p0mean_ps[4]; c0[1] = dze_p1_p0mean_ps[4]; c0[2] = dze_p2_p0mean_ps[4]; }
    else if(sect==1&&arm==1) { c0[0] = dze_p0_p0mean_ps[5]; c0[1] = dze_p1_p0mean_ps[5]; c0[2] = dze_p2_p0mean_ps[5]; }
    else if(sect==2&&arm==1) { c0[0] = dze_p0_p0mean_ps[6]; c0[1] = dze_p1_p0mean_ps[6]; c0[2] = dze_p2_p0mean_ps[6]; }
    else if(sect==3&&arm==1) { c0[0] = dze_p0_p0mean_ps[7]; c0[1] = dze_p1_p0mean_ps[7]; c0[2] = dze_p2_p0mean_ps[7]; }
    
    //p1 
    if(sect==0&&arm==0) { c1[0] = dze_p0_p1mean_ps[0]; c1[1] = dze_p1_p1mean_ps[0]; c1[2] = dze_p2_p1mean_ps[0]; }
    else if(sect==1&&arm==0) { c1[0] = dze_p0_p1mean_ps[1]; c1[1] = dze_p1_p1mean_ps[1]; c1[2] = dze_p2_p1mean_ps[1]; }
    else if(sect==2&&arm==0) { c1[0] = dze_p0_p1mean_ps[2]; c1[1] = dze_p1_p1mean_ps[2]; c1[2] = dze_p2_p1mean_ps[2]; }
    else if(sect==3&&arm==0) { c1[0] = dze_p0_p1mean_ps[3]; c1[1] = dze_p1_p1mean_ps[3]; c1[2] = dze_p2_p1mean_ps[3]; }
    else if(sect==0&&arm==1) { c1[0] = dze_p0_p1mean_ps[4]; c1[1] = dze_p1_p1mean_ps[4]; c1[2] = dze_p2_p1mean_ps[4]; }
    else if(sect==1&&arm==1) { c1[0] = dze_p0_p1mean_ps[5]; c1[1] = dze_p1_p1mean_ps[5]; c1[2] = dze_p2_p1mean_ps[5]; }
    else if(sect==2&&arm==1) { c1[0] = dze_p0_p1mean_ps[6]; c1[1] = dze_p1_p1mean_ps[6]; c1[2] = dze_p2_p1mean_ps[6]; }
    else if(sect==3&&arm==1) { c1[0] = dze_p0_p1mean_ps[7]; c1[1] = dze_p1_p1mean_ps[7]; c1[2] = dze_p2_p1mean_ps[7]; }
    //p2
    if(sect==0&&arm==0) { c2[0] = dze_p0_p2mean_ps[0]; c2[1] = dze_p1_p2mean_ps[0]; c2[2] = dze_p2_p2mean_ps[0]; }
    else if(sect==1&&arm==0) { c2[0] = dze_p0_p2mean_ps[1]; c2[1] = dze_p1_p2mean_ps[1]; c2[2] = dze_p2_p2mean_ps[1]; }
    else if(sect==2&&arm==0) { c2[0] = dze_p0_p2mean_ps[2]; c2[1] = dze_p1_p2mean_ps[2]; c2[2] = dze_p2_p2mean_ps[2]; }
    else if(sect==3&&arm==0) { c2[0] = dze_p0_p2mean_ps[3]; c2[1] = dze_p1_p2mean_ps[3]; c2[2] = dze_p2_p2mean_ps[3]; }
    else if(sect==0&&arm==1) { c2[0] = dze_p0_p2mean_ps[4]; c2[1] = dze_p1_p2mean_ps[4]; c2[2] = dze_p2_p2mean_ps[4]; }
    else if(sect==1&&arm==1) { c2[0] = dze_p0_p2mean_ps[5]; c2[1] = dze_p1_p2mean_ps[5]; c2[2] = dze_p2_p2mean_ps[5]; }
    else if(sect==2&&arm==1) { c2[0] = dze_p0_p2mean_ps[6]; c2[1] = dze_p1_p2mean_ps[6]; c2[2] = dze_p2_p2mean_ps[6]; }
    else if(sect==3&&arm==1) { c2[0] = dze_p0_p2mean_ps[7]; c2[1] = dze_p1_p2mean_ps[7]; c2[2] = dze_p2_p2mean_ps[7]; }
    //sigma p0

    if(sect==0&&arm==0){ c0s[0] = dze_p0_p0sigma_ps[0]; c0s[1] = dze_p1_p0sigma_ps[0]; c0s[2] = dze_p2_p0sigma_ps[0];}
    else if(sect==1&&arm==0){ c0s[0] = dze_p0_p0sigma_ps[1]; c0s[1] = dze_p1_p0sigma_ps[1]; c0s[2] = dze_p2_p0sigma_ps[1];}
    else if(sect==2&&arm==0){ c0s[0] = dze_p0_p0sigma_ps[2]; c0s[1] = dze_p1_p0sigma_ps[2]; c0s[2] = dze_p2_p0sigma_ps[2];}
    else if(sect==3&&arm==0){ c0s[0] = dze_p0_p0sigma_ps[3]; c0s[1] = dze_p1_p0sigma_ps[3]; c0s[2] = dze_p2_p0sigma_ps[3];}
    else if(sect==0&&arm==1){ c0s[0] = dze_p0_p0sigma_ps[4]; c0s[1] = dze_p1_p0sigma_ps[4]; c0s[2] = dze_p2_p0sigma_ps[4];}
    else if(sect==1&&arm==1){ c0s[0] = dze_p0_p0sigma_ps[5]; c0s[1] = dze_p1_p0sigma_ps[5]; c0s[2] = dze_p2_p0sigma_ps[5];}
    else if(sect==2&&arm==1){ c0s[0] = dze_p0_p0sigma_ps[6]; c0s[1] = dze_p1_p0sigma_ps[6]; c0s[2] = dze_p2_p0sigma_ps[6];}
    else if(sect==3&&arm==1){ c0s[0] = dze_p0_p0sigma_ps[7]; c0s[1] = dze_p1_p0sigma_ps[7]; c0s[2] = dze_p2_p0sigma_ps[7];}
    //sigma p1
    if(sect==0&&arm==0){ c1s[0] = dze_p0_p1sigma_ps[0]; c1s[1] = dze_p1_p1sigma_ps[0]; c1s[2] = dze_p2_p1sigma_ps[0];}
    else if(sect==1&&arm==0){ c1s[0] = dze_p0_p1sigma_ps[1]; c1s[1] = dze_p1_p1sigma_ps[1]; c1s[2] = dze_p2_p1sigma_ps[1];}
    else if(sect==2&&arm==0){ c1s[0] = dze_p0_p1sigma_ps[2]; c1s[1] = dze_p1_p1sigma_ps[2]; c1s[2] = dze_p2_p1sigma_ps[2];}
    else if(sect==3&&arm==0){ c1s[0] = dze_p0_p1sigma_ps[3]; c1s[1] = dze_p1_p1sigma_ps[3]; c1s[2] = dze_p2_p1sigma_ps[3];}
    else if(sect==0&&arm==1){ c1s[0] = dze_p0_p1sigma_ps[4]; c1s[1] = dze_p1_p1sigma_ps[4]; c1s[2] = dze_p2_p1sigma_ps[4];}
    else if(sect==1&&arm==1){ c1s[0] = dze_p0_p1sigma_ps[5]; c1s[1] = dze_p1_p1sigma_ps[5]; c1s[2] = dze_p2_p1sigma_ps[5];}
    else if(sect==2&&arm==1){ c1s[0] = dze_p0_p1sigma_ps[6]; c1s[1] = dze_p1_p1sigma_ps[6]; c1s[2] = dze_p2_p1sigma_ps[6];}
    else if(sect==3&&arm==1){ c1s[0] = dze_p0_p1sigma_ps[7]; c1s[1] = dze_p1_p1sigma_ps[7]; c1s[2] = dze_p2_p1sigma_ps[7];}
    //sigma p2
    if(sect==0&&arm==0){ c2s[0] = dze_p0_p2sigma_ps[0]; c2s[1] = dze_p1_p2sigma_ps[0]; c2s[2] = dze_p2_p2sigma_ps[0];}
    else if(sect==1&&arm==0){ c2s[0] = dze_p0_p2sigma_ps[1]; c2s[1] = dze_p1_p2sigma_ps[1]; c2s[2] = dze_p2_p2sigma_ps[1];}
    else if(sect==2&&arm==0){ c2s[0] = dze_p0_p2sigma_ps[2]; c2s[1] = dze_p1_p2sigma_ps[2]; c2s[2] = dze_p2_p2sigma_ps[2];}
    else if(sect==3&&arm==0){ c2s[0] = dze_p0_p2sigma_ps[3]; c2s[1] = dze_p1_p2sigma_ps[3]; c2s[2] = dze_p2_p2sigma_ps[3];}
    else if(sect==0&&arm==1){ c2s[0] = dze_p0_p2sigma_ps[4]; c2s[1] = dze_p1_p2sigma_ps[4]; c2s[2] = dze_p2_p2sigma_ps[4];}
    else if(sect==1&&arm==1){ c2s[0] = dze_p0_p2sigma_ps[5]; c2s[1] = dze_p1_p2sigma_ps[5]; c2s[2] = dze_p2_p2sigma_ps[5];}
    else if(sect==2&&arm==1){ c2s[0] = dze_p0_p2sigma_ps[6]; c2s[1] = dze_p1_p2sigma_ps[6]; c2s[2] = dze_p2_p2sigma_ps[6];}
    else if(sect==3&&arm==1){ c2s[0] = dze_p0_p2sigma_ps[7]; c2s[1] = dze_p1_p2sigma_ps[7]; c2s[2] = dze_p2_p2sigma_ps[7];}
    
    }

else if(alpha<0)
{
    //p0
    if(sect==0&&arm==0) { c0[0] = dze_p0_p0mean_el[0]; c0[1] = dze_p1_p0mean_el[0]; c0[2] = dze_p2_p0mean_el[0]; }
    else if(sect==1&&arm==0) { c0[0] = dze_p0_p0mean_el[1]; c0[1] = dze_p1_p0mean_el[1]; c0[2] = dze_p2_p0mean_el[1]; }
    else if(sect==2&&arm==0) { c0[0] = dze_p0_p0mean_el[2]; c0[1] = dze_p1_p0mean_el[2]; c0[2] = dze_p2_p0mean_el[2]; }
    else if(sect==3&&arm==0) { c0[0] = dze_p0_p0mean_el[3]; c0[1] = dze_p1_p0mean_el[3]; c0[2] = dze_p2_p0mean_el[3]; }
    else if(sect==0&&arm==1) { c0[0] = dze_p0_p0mean_el[4]; c0[1] = dze_p1_p0mean_el[4]; c0[2] = dze_p2_p0mean_el[4]; }
    else if(sect==1&&arm==1) { c0[0] = dze_p0_p0mean_el[5]; c0[1] = dze_p1_p0mean_el[5]; c0[2] = dze_p2_p0mean_el[5]; }
    else if(sect==2&&arm==1) { c0[0] = dze_p0_p0mean_el[6]; c0[1] = dze_p1_p0mean_el[6]; c0[2] = dze_p2_p0mean_el[6]; }
    else if(sect==3&&arm==1) { c0[0] = dze_p0_p0mean_el[7]; c0[1] = dze_p1_p0mean_el[7]; c0[2] = dze_p2_p0mean_el[7]; }
    //p1
    if(sect==0&&arm==0) { c1[0] = dze_p0_p1mean_el[0]; c1[1] = dze_p1_p1mean_el[0]; c1[2] = dze_p2_p1mean_el[0]; }
    else if(sect==1&&arm==0) { c1[0] = dze_p0_p1mean_el[1]; c1[1] = dze_p1_p1mean_el[1]; c1[2] = dze_p2_p1mean_el[1]; }
    else if(sect==2&&arm==0) { c1[0] = dze_p0_p1mean_el[2]; c1[1] = dze_p1_p1mean_el[2]; c1[2] = dze_p2_p1mean_el[2]; }
    else if(sect==3&&arm==0) { c1[0] = dze_p0_p1mean_el[3]; c1[1] = dze_p1_p1mean_el[3]; c1[2] = dze_p2_p1mean_el[3]; }
    else if(sect==0&&arm==1) { c1[0] = dze_p0_p1mean_el[4]; c1[1] = dze_p1_p1mean_el[4]; c1[2] = dze_p2_p1mean_el[4]; }
    else if(sect==1&&arm==1) { c1[0] = dze_p0_p1mean_el[5]; c1[1] = dze_p1_p1mean_el[5]; c1[2] = dze_p2_p1mean_el[5]; }
    else if(sect==2&&arm==1) { c1[0] = dze_p0_p1mean_el[6]; c1[1] = dze_p1_p1mean_el[6]; c1[2] = dze_p2_p1mean_el[6]; }
    else if(sect==3&&arm==1) { c1[0] = dze_p0_p1mean_el[7]; c1[1] = dze_p1_p1mean_el[7]; c1[2] = dze_p2_p1mean_el[7]; }
    //p2
    if(sect==0&&arm==0) { c2[0] = dze_p0_p2mean_el[0]; c2[1] = dze_p1_p2mean_el[0]; c2[2] = dze_p2_p2mean_el[0]; }
    else if(sect==1&&arm==0) { c2[0] = dze_p0_p2mean_el[1]; c2[1] = dze_p1_p2mean_el[1]; c2[2] = dze_p2_p2mean_el[1]; }
    else if(sect==2&&arm==0) { c2[0] = dze_p0_p2mean_el[2]; c2[1] = dze_p1_p2mean_el[2]; c2[2] = dze_p2_p2mean_el[2]; }
    else if(sect==3&&arm==0) { c2[0] = dze_p0_p2mean_el[3]; c2[1] = dze_p1_p2mean_el[3]; c2[2] = dze_p2_p2mean_el[3]; }
    else if(sect==0&&arm==1) { c2[0] = dze_p0_p2mean_el[4]; c2[1] = dze_p1_p2mean_el[4]; c2[2] = dze_p2_p2mean_el[4]; }
    else if(sect==1&&arm==1) { c2[0] = dze_p0_p2mean_el[5]; c2[1] = dze_p1_p2mean_el[5]; c2[2] = dze_p2_p2mean_el[5]; }
    else if(sect==2&&arm==1) { c2[0] = dze_p0_p2mean_el[6]; c2[1] = dze_p1_p2mean_el[6]; c2[2] = dze_p2_p2mean_el[6]; }
    else if(sect==3&&arm==1) { c2[0] = dze_p0_p2mean_el[7]; c2[1] = dze_p1_p2mean_el[7]; c2[2] = dze_p2_p2mean_el[7]; }
    //sigma p0
    if(sect==0&&arm==0){ c0s[0] = dze_p0_p0sigma_el[0]; c0s[1] = dze_p1_p0sigma_el[0]; c0s[2] = dze_p2_p0sigma_el[0];}
    else if(sect==1&&arm==0){ c0s[0] = dze_p0_p0sigma_el[1]; c0s[1] = dze_p1_p0sigma_el[1]; c0s[2] = dze_p2_p0sigma_el[1];}
    else if(sect==2&&arm==0){ c0s[0] = dze_p0_p0sigma_el[2]; c0s[1] = dze_p1_p0sigma_el[2]; c0s[2] = dze_p2_p0sigma_el[2];}
    else if(sect==3&&arm==0){ c0s[0] = dze_p0_p0sigma_el[3]; c0s[1] = dze_p1_p0sigma_el[3]; c0s[2] = dze_p2_p0sigma_el[3];}
    else if(sect==0&&arm==1){ c0s[0] = dze_p0_p0sigma_el[4]; c0s[1] = dze_p1_p0sigma_el[4]; c0s[2] = dze_p2_p0sigma_el[4];}
    else if(sect==1&&arm==1){ c0s[0] = dze_p0_p0sigma_el[5]; c0s[1] = dze_p1_p0sigma_el[5]; c0s[2] = dze_p2_p0sigma_el[5];}
    else if(sect==2&&arm==1){ c0s[0] = dze_p0_p0sigma_el[6]; c0s[1] = dze_p1_p0sigma_el[6]; c0s[2] = dze_p2_p0sigma_el[6];}
    else if(sect==3&&arm==1){ c0s[0] = dze_p0_p0sigma_el[7]; c0s[1] = dze_p1_p0sigma_el[7]; c0s[2] = dze_p2_p0sigma_el[7];}
    //sigma p1
    if(sect==0&&arm==0){ c1s[0] = dze_p0_p1sigma_el[0]; c1s[1] = dze_p1_p1sigma_el[0]; c1s[2] = dze_p2_p1sigma_el[0];}
    else if(sect==1&&arm==0){ c1s[0] = dze_p0_p1sigma_el[1]; c1s[1] = dze_p1_p1sigma_el[1]; c1s[2] = dze_p2_p1sigma_el[1];}
    else if(sect==2&&arm==0){ c1s[0] = dze_p0_p1sigma_el[2]; c1s[1] = dze_p1_p1sigma_el[2]; c1s[2] = dze_p2_p1sigma_el[2];}
    else if(sect==3&&arm==0){ c1s[0] = dze_p0_p1sigma_el[3]; c1s[1] = dze_p1_p1sigma_el[3]; c1s[2] = dze_p2_p1sigma_el[3];}
    else if(sect==0&&arm==1){ c1s[0] = dze_p0_p1sigma_el[4]; c1s[1] = dze_p1_p1sigma_el[4]; c1s[2] = dze_p2_p1sigma_el[4];}
    else if(sect==1&&arm==1){ c1s[0] = dze_p0_p1sigma_el[5]; c1s[1] = dze_p1_p1sigma_el[5]; c1s[2] = dze_p2_p1sigma_el[5];}
    else if(sect==2&&arm==1){ c1s[0] = dze_p0_p1sigma_el[6]; c1s[1] = dze_p1_p1sigma_el[6]; c1s[2] = dze_p2_p1sigma_el[6];}
    else if(sect==3&&arm==1){ c1s[0] = dze_p0_p1sigma_el[7]; c1s[1] = dze_p1_p1sigma_el[7]; c1s[2] = dze_p2_p1sigma_el[7];}
    //sigma p2
    if(sect==0&&arm==0){ c2s[0] = dze_p0_p2sigma_el[0]; c2s[1] = dze_p1_p2sigma_el[0]; c2s[2] = dze_p2_p2sigma_el[0];}
    else if(sect==1&&arm==0){ c2s[0] = dze_p0_p2sigma_el[1]; c2s[1] = dze_p1_p2sigma_el[1]; c2s[2] = dze_p2_p2sigma_el[1];}
    else if(sect==2&&arm==0){ c2s[0] = dze_p0_p2sigma_el[2]; c2s[1] = dze_p1_p2sigma_el[2]; c2s[2] = dze_p2_p2sigma_el[2];}
    else if(sect==3&&arm==0){ c2s[0] = dze_p0_p2sigma_el[3]; c2s[1] = dze_p1_p2sigma_el[3]; c2s[2] = dze_p2_p2sigma_el[3];}
    else if(sect==0&&arm==1){ c2s[0] = dze_p0_p2sigma_el[4]; c2s[1] = dze_p1_p2sigma_el[4]; c2s[2] = dze_p2_p2sigma_el[4];}
    else if(sect==1&&arm==1){ c2s[0] = dze_p0_p2sigma_el[5]; c2s[1] = dze_p1_p2sigma_el[5]; c2s[2] = dze_p2_p2sigma_el[5];}
    else if(sect==2&&arm==1){ c2s[0] = dze_p0_p2sigma_el[6]; c2s[1] = dze_p1_p2sigma_el[6]; c2s[2] = dze_p2_p2sigma_el[6];}
    else if(sect==3&&arm==1){ c2s[0] = dze_p0_p2sigma_el[7]; c2s[1] = dze_p1_p2sigma_el[7]; c2s[2] = dze_p2_p2sigma_el[7];}
    
}

double p0_mean=0, p1_mean=0, /*p2_mean=0,*/ offset=0;
double p0_sigma=0, p1_sigma=0, p2_sigma=0, sigma=1;

p0_mean = c0[0]+ c0[1]/mom + c0[2]/mom/mom;
p1_mean = c1[0]+ c1[1]/mom + c1[2]/mom/mom;
//p2_mean = c2[0]+ c2[1]/mom + c2[2]/mom/mom;
if (c2[0] && c2[1] && c2[2]); // just to mute the cc1plus error message
offset  = p0_mean + p1_mean*beta;

p0_sigma = c0s[0]+ c0s[1]/mom + c0s[2]/mom/mom;
p1_sigma = c1s[0]+ c1s[1]/mom + c1s[2]/mom/mom;
p2_sigma = c2s[0]+ c2s[1]/mom + c2s[2]/mom/mom;
sigma    = p0_sigma + p1_sigma*beta + p2_sigma*beta*beta;

return (emcdze - offset) / sigma;

}

float sdep_recal(float ecore, float pt, float mom, float alpha, short sect, short arm)
{

    float emcsdep  = 0, mean=0;
    float sig_sdep = 1;
    Double_t *par=0, *pars=0;


//Dep Mean parameters
Double_t dp_e0p[7] = { -0.081025, 0.670777, 2.23539, 1.47572, 0.885547, 0.137012, 0 };
Double_t dp_e1p[7] = { -0.037656, -0.84721, 2.16574, 0.07074, 0.430934, 0.436348, 0 };
Double_t dp_e2p[7] = { -0.0411144, 0.281949, 3.32729, 0.371411, 0.474736, 0.27048, 0 };
Double_t dp_e3p[7] = { -0.0278338, -0.620562, 3.55689, 0.102142, 0.335289, 0.30974, 0 };
Double_t dp_w0p[7] = { -0.0263468, -1.22284, 3.16499, 0.0634899, 0.336075, 0.354744, 0 };
Double_t dp_w1p[7] = { -0.0634099, -0.247908, 3.53556, 0.179857, 0.416263, 0.301505, 0 };
Double_t dp_w2p[7] = { -0.0437468, -0.98243, 3.73741, 0.0613009, 0.301976, 0.344715, 0 };
Double_t dp_w3p[7] = { -0.0375542, -1.4724, 2.96851, 0.034417, 0.320335, 0.424441, 0 };
/*Double_t dp_e0m[7] = { -0.155643, 1.13518, 2.39212, 2.56943, 0.896782, 0.0963064, 0 };
Double_t dp_e1m[7] = { 0.0543585, 0.482791, 1.13946, 2.04926, 1.36714, 0.16602, 0 };
Double_t dp_e2m[7] = { -0.0417957, -0.836255, 4.58815, 0.037568, 0.207307, 0.366849, 0 };
Double_t dp_e3m[7] = { -0.0291071, -0.767334, 4.07147, 0.058681, 0.283761, 0.332247, 0 };
Double_t dp_w0m[7] = { -0.0184534, -1.64521, 2.79835, 0.0372828, 0.281742, 0.38216, 0 };
Double_t dp_w1m[7] = { -0.0739068, 0.153175, 8.14693, 0.0459112, 0.224088, 0.336499, 0 };
Double_t dp_w2m[7] = { -0.0407983, -1.01674, 4.23303, 0.0440477, 0.239592, 0.356217, 0 };
Double_t dp_w3m[7] = { -0.0375542, -1.4724, 2.96851, 0.034417, 0.320335, 0.424441, 0 };
*/

//Dep Sigma parameters
Double_t dps_e0p[6] = { -1.69776e-08, 0.0837528, 8.28569e-09, 0, 0, 0  };
Double_t dps_e1p[6] = { -0.0172425, 0.083578, 0.0335742, 0, 0, 0  };
Double_t dps_e2p[6] = { 2.23356e-08, 0.0805406, 2.73829e-08, 0, 0, 0  };
Double_t dps_e3p[6] = { 0.0701768, 0.0657186, -5.35636e-08, 0, 0, 0  };
Double_t dps_w0p[6] = { 0.089356, 0.058372, 3.21838e-09, 0, 0, 0  };
Double_t dps_w1p[6] = { 0.0799908, 0.0606848, -4.03874e-09, 0, 0, 0  };
Double_t dps_w2p[6] = { 2.62019e-08, 0.0803566, -4.35541e-12, 0, 0, 0  };
Double_t dps_w3p[6] = { 0.0511898, 0.076752, -0.0259391, 0, 0, 0  };
/*Double_t dps_e0m[6] = { 6.35716e-08, 0.0868694, 0.0442007, 0, 0, 0  };
Double_t dps_e1m[6] = { 0.0461827, 0.0762638, 0.0328909, 0, 0, 0  };
Double_t dps_e2m[6] = { -7.82583e-08, 0.0814499, 0.0516041, 0, 0, 0  };
Double_t dps_e3m[6] = { 1.71135e-07, 0.0817914, 0.0577669, 0, 0, 0  };
Double_t dps_w0m[6] = { 0.00438151, 0.0843771, -0.0615416, 0, 0, 0  };
Double_t dps_w1m[6] = { 0.333859, 0.0995748, -0.0643139, 0, 0, 0  };
Double_t dps_w2m[6] = { 1.73404e-06, 0.0800283, 0.0483138, 0, 0, 0  };
Double_t dps_w3m[6] = { 3.47357e-08, 0.0769807, 0.0789571, 0, 0, 0  };
*/
/*  //Diffrent pars for + and -   
    //Dep Mean parameters
Double_t dp_e0p[7] = { -0.0712469, 0.0148469, -0.0119918, 0, 0, 0, 0 };
Double_t dp_e1p[7] = { -0.0552445, -0.0102827, -0.00821183, 0, 0, 0, 0 };
Double_t dp_e2p[7] = { -0.150604, 0.115982, -0.0271458, 0, 0, 0, 0 };
Double_t dp_e3p[7] = { -0.121611, 0.0998308, -0.0304693, 0, 0, 0, 0 };
Double_t dp_w0p[7] = { -0.104317, 0.0731106, -0.0147092, 0, 0, 0, 0 };
Double_t dp_w1p[7] = { -0.136328, 0.0819208, -0.0199537, 0, 0, 0, 0 };
Double_t dp_w2p[7] = { -0.0964937, 0.0520491, -0.0131929, 0, 0, 0, 0 };
Double_t dp_w3p[7] = { -0.0770892, 0.0410956, -0.0123915, 0, 0, 0, 0 };
Double_t dp_e0m[7] = { -0.108772, 0.0445975, -0.0185499, 0, 0, 0, 0 };
Double_t dp_e1m[7] = { -0.06487, 0.00206188, -0.00990747, 0, 0, 0, 0 };
Double_t dp_e2m[7] = { -0.101838, 0.067169, -0.0169417, 0, 0, 0, 0 };
Double_t dp_e3m[7] = { -0.087322, 0.0584302, -0.0142258, 0, 0, 0, 0 };
Double_t dp_w0m[7] = { -0.0865523, 0.0624543, -0.0138085, 0, 0, 0, 0 };
Double_t dp_w1m[7] = { -0.187035, 0.129029, -0.0278442, 0, 0, 0, 0 };
Double_t dp_w2m[7] = { -0.113187, 0.0764822, -0.0171862, 0, 0, 0, 0 };
Double_t dp_w3m[7] = { -0.0716427, 0.0413307, -0.0128599, 0, 0, 0, 0 };

//Dep Sigma parameters

Double_t dps_e0p[6] = { 3.97126e-07, 0.0895508, -0.02695, 0, 0, 0  };
Double_t dps_e1p[6] = { -2.42822e-08, 0.0910714, 5.49271e-08, 0, 0, 0  };
Double_t dps_e2p[6] = { 1.11183e-14, 0.085158, -7.97847e-14, 0, 0, 0  };
Double_t dps_e3p[6] = { -3.68848e-09, 0.0996946, 1.05044e-14, 0, 0, 0  };
Double_t dps_w0p[6] = { 2.09134e-07, 0.0848762, 0.0563655, 0, 0, 0  };
Double_t dps_w1p[6] = { 4.28525e-08, 0.0821814, 0.0555968, 0, 0, 0  };
Double_t dps_w2p[6] = { 9.15967e-09, 0.0812482, 0.0439367, 0, 0, 0  };
Double_t dps_w3p[6] = { 1.22755e-08, 0.0846759, 0.0365077, 0, 0, 0  };
Double_t dps_e0m[6] = { -6.62894e-15, 0.0913325, 1.05044e-14, 0, 0, 0  };
Double_t dps_e1m[6] = { -1.19109e-14, 0.0826491, -1.52629e-15, 0, 0, 0  };
Double_t dps_e2m[6] = { -4.22587e-07, 0.0822174, 0.0478108, 0, 0, 0  };
Double_t dps_e3m[6] = { -5.00344e-08, 0.0824408, 0.0542138, 0, 0, 0  };
Double_t dps_w0m[6] = { 2.8974e-08, 0.0847337, 0.0605299, 0, 0, 0  };
Double_t dps_w1m[6] = { 4.87332e-09, 0.0815454, 0.0615186, 0, 0, 0  };
Double_t dps_w2m[6] = { 1.30104e-09, 0.0799719, 0.0507942, 0, 0, 0  };
Double_t dps_w3m[6] = { 1.60927e-07, 0.0839809, 0.0443719, 0, 0, 0  };
*/

 if(alpha>0) 
    { 
        if(sect==0 && arm==0)      {par = &dp_e0p[0];  pars = &dps_e0p[0]; } 
        else if(sect==1 && arm==0) {par = &dp_e1p[0];  pars = &dps_e1p[0]; } 
        else if(sect==2 && arm==0) {par = &dp_e2p[0];  pars = &dps_e2p[0]; } 
        else if(sect==3 && arm==0) {par = &dp_e3p[0];  pars = &dps_e3p[0]; } 
        else if(sect==0 && arm==1) {par = &dp_w0p[0];  pars = &dps_w0p[0]; } 
        else if(sect==1 && arm==1) {par = &dp_w1p[0];  pars = &dps_w1p[0]; } 
        else if(sect==2 && arm==1) {par = &dp_w2p[0];  pars = &dps_w2p[0]; } 
        else if(sect==3 && arm==1) {par = &dp_w3p[0];  pars = &dps_w3p[0]; } 
         
    } 
 if(alpha<0) 
 { 
     
     /*if(sect==0 && arm==0)      {par = &dp_e0m[0]; pars = &dps_e0m[0]; } 
     else if(sect==1 && arm==0) {par = &dp_e1m[0]; pars = &dps_e1m[0]; } 
     else if(sect==2 && arm==0) {par = &dp_e2m[0]; pars = &dps_e2m[0]; } 
     else if(sect==3 && arm==0) {par = &dp_e3m[0]; pars = &dps_e3m[0]; } 
     else if(sect==0 && arm==1) {par = &dp_w0m[0]; pars = &dps_w0m[0]; } 
     else if(sect==1 && arm==1) {par = &dp_w1m[0]; pars = &dps_w1m[0]; } 
     else if(sect==2 && arm==1) {par = &dp_w2m[0]; pars = &dps_w2m[0]; } 
     else if(sect==3 && arm==1) {par = &dp_w3m[0]; pars = &dps_w3m[0]; } 
     */
         
     if(sect==0 && arm==0)      {par = &dp_e0p[0]; pars = &dps_e0p[0]; } 
     else if(sect==1 && arm==0) {par = &dp_e1p[0]; pars = &dps_e1p[0]; } 
     else if(sect==2 && arm==0) {par = &dp_e2p[0]; pars = &dps_e2p[0]; } 
     else if(sect==3 && arm==0) {par = &dp_e3p[0]; pars = &dps_e3p[0]; } 
     else if(sect==0 && arm==1) {par = &dp_w0p[0]; pars = &dps_w0p[0]; } 
     else if(sect==1 && arm==1) {par = &dp_w1p[0]; pars = &dps_w1p[0]; } 
     else if(sect==2 && arm==1) {par = &dp_w2p[0]; pars = &dps_w2p[0]; } 
     else if(sect==3 && arm==1) {par = &dp_w3p[0]; pars = &dps_w3p[0]; } 
 
 } 



    if(par && pars)  
    { 
      mean  = par[0] - exp(par[1] - par[2]*pt) +   
      (0.5*par[3]*par[4]/TMath::Pi())/TMath::Max(1.e-10, (pt - par[5])*(pt - par[5]) + .25*par[4]*par[4]);  
        
      //.......mean = par[0] + par[1]/pt + par[2]/(pt*pt);

      sig_sdep = sqrt(pars[0]*pars[0] + (pars[1]*pars[1])/pt + pars[2]*pars[2]*pt*pt);// + pars[3];   
      //sig_sdep = sqrt((pars[0]*pars[0])/(x[0]*x[0]) + pars[1]*pars[1]) + pars[2];
      
      emcsdep = ecore/mom - 1 - mean; 
      return emcsdep/sig_sdep; 
    }
    else return -999;


}

