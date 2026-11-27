% murrell_mekf.m
% VERBATIM transcription of PDR_Second_Draft_ADCS.pdf, Appendix 8.2 Murrell's Version MEKF code (pages 54-57).
% Source: General/I - Start Here/PDR_Second_Draft_ADCS.pdf
% Only changes: page numbers removed, lines that the PDF wrapped re-joined.
% Nothing was fixed or cleaned up -- bugs in the original are preserved on purpose.

clc;

%EXTENDED KALMAN FILTER (GYRO + TAM + Sun Sensor)
Rk0=((0.057/3)^(2))*eye(6);      %Measurement Noise Matrix
%Rk0=[(50*10^(-9))^2*eye(3),zeros(3);zeros(3),0.05^2*eye(3)];
Rk=Rk0;
pq=(3.0462*10^(-6))*eye(3);     %Error Covariance Matrix of error quaternion
pb=(9.4018*10^(-13))*eye(3);    %Error Covariance Matrix of gyro bias
P0=[pq,zeros(3);zeros(3),pb];   %State Covariance Matrix
%%%GYRO MODEL :
%b=((0.1*pi)/(3600*180))*[1;1;1]; %initial bias
b=((0.0072*pi)/(180))*[1;1;1]; %initial bias
    %Gyro Noise Parameters
    sig_u=sqrt(10)*10^(-10);
    sig_v=sqrt(10)*10^(-7);
alpha=1;

for M=1:1:1
    RMS_theta=0;

%q=q0;
P=P0;
del_t=1;
%%%%
del_x=zeros(6,1);
T=1;
Area_b1=Area_Body(:,1);
Area_b2=Area_Body(:,6);
Area_b3=Area_Body(:,2);
b_act=b;
for t=1:del_t:5400
    time(T)=t;
    Area_e1=Area(:,1,T);
    Area_e2=Area(:,6,T);
    Area_e3=Area(:,2,T);
    %%%MEASUREMENT
r1=Magnetic_Field_ECI(:,t);
r1=r1/norm(r1);
e_r1=[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
r1=r1+e_r1;
r1=r1/norm(r1);
r2=Sun_Intensity_Satellite(:,t);
r2=r2/norm(r2);
e_r2=[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
r2=r2+e_r2;

r2=r2/norm(r2);
    r_i=[r1,r2];
b1_meas=Magnetic_Field_Body(:,t);
b1_meas=b1_meas/norm(b1_meas);
e_b1=[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
b1_meas=b1_meas+e_b1;
b1_meas=b1_meas/norm(b1_meas);
b2_meas=Sun_Intensity_Body(:,t);
b2_meas=b2_meas/norm(b2_meas);
e_b2=[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
b2_meas=b2_meas+e_b2;
b2_meas=b2_meas/norm(b2_meas);
b_i_meas=[b1_meas,b2_meas];
    if T==1
    q=Quat_QUEST(b1_meas,b2_meas,r1,r2);
    end
 %%%PROPAGATION
    eps_q=[q(4),-q(3),q(2);q(3),q(4),-q(1);-q(2),q(1),q(4);-q(1),-q(2),-q(3)];
   % w=Ang_Vel_Satellite(:,t);
    b_act= b_act + b_act*0.0001*(2*rand-1);
    w=Ang_Vel_Satellite(:,t)+b_act;
    %
    w_cross=[0,-w(3),w(2);w(3),0,-w(1);-w(2),w(1),0];
    F=[-w_cross,-eye(3);zeros(3),zeros(3)];
    G=[-eye(3),zeros(3);zeros(3),eye(3)];
    %G=[-eye(3)*del_t-w_cross*(del_t^2)/2,-eye(3)*(del_t^2)/2;zeros(3),del_t*eye(3)];
    Q=[sig_v^(2)*eye(3),zeros(3);zeros(3),sig_u^(2)*eye(3)];
    phi=eye(6,6)+F*del_t;
    P=phi*P*phi'+G*Q*G';
    %
    A = [q(4)^2+q(1)^2-q(2)^2-q(3)^2,2*(q(1)*q(2)-q(4)*q(3)),2*(q(4)*q(2)+q(1)*q(3));2*(q(4)*q(3)+q(1)*q(2)),q(4)^2-q(1)^2+q(2)^2-q(3)^2,2*(q(2)*q(3)-q(4)*q(1));2*(q(1)*q(3)-q(4)*q(2)),2*(q(4)*q(1)+q(2)*q(3)),q(4)^2-q(1)^2-q(2)^2+q(3)^2]'; %Attitude matrix
    del_x=zeros(6,1);
    for i=1:1:2
    y = [b_i_meas(:,i);zeros(3,1)];
    b1 = A*r_i(:,i);
    h = [b1;zeros(3,1)];
    quat_in(:,T)=q;
    %%%GAIN
    b1_cross = [0,-b1(3),b1(2);b1(3),0,-b1(1);-b1(2),b1(1),0];
    H = [b1_cross,zeros(3);zeros(3,6)];        %Observation Sensitivity Matrix
    %Rk=Rk0+H*P*H';
    K = P*H'/(H*P*H'+Rk);   %Kalman Gain
    %%%UPDATE
    P=(eye(6)-K*H)*P;
    del_x = del_x+K*(y-h-H*del_x);
    end
    %%%RESET
    %del_x = K*(y-h);
    del_theta = del_x(1:3,1);
    del_b = del_x(4:6,1);
    Delta_BIAS(:,t)=del_b;
    q = q + 0.5*eps_q*del_theta;
    q=q/norm(q);
    quat(:,T)=q;
    b = b + del_b;
    B1_err1(T)=del_b(1)*180/pi;%((b_act(1)-b(1))*100)/(b_act(1));   %change in x-axis
    B1_err2(T)=del_b(2)*180/pi;%((b_act(1)-b(1))*100)/(b_act(1));
    B1_err3(T)=del_b(3)*180/pi;%((b_act(1)-b(1))*100)/(b_act(1));
    A=[q(4)^2+q(1)^2-q(2)^2-q(3)^2,2*(q(1)*q(2)-q(4)*q(3)),2*(q(4)*q(2)+q(1)*q(3));2*(q(4)*q(3)+q(1)*q(2)),q(4)^2-q(1)^2+q(2)^2-q(3)^2,2*(q(2)*q(3)-q(4)*q(1));2*(q(1)*q(3)-q(4)*q(2)),2*(q(4)*q(1)+q(2)*q(3)),q(4)^2-q(1)^2-q(2)^2+q(3)^2]';

    z=w-b;
    shy=(sin(0.5*norm(z)*del_t)*z)/norm(z);
    shy_cross=[0,-shy(3),shy(2);shy(3),0,-shy(1);-shy(2),shy(1),0];
    THETA=[cos(0.5*norm(z)*del_t)*eye(3)-shy_cross,shy;-shy',cos(0.5*norm(z)*del_t)];
    q=THETA*q;

   Dtheta_roll(T)=del_theta(1,1);

   Dtheta_pitch(T)=del_theta(2,1);

   Dtheta_yaw(T)=del_theta(3,1);

   DB(T)=del_b(1,1);

   %W_TRUE(T)=w_true(1);
   %W(T)=w(1);
   QUATER(:,T)=q;
   ASD(T)=QUATER(4,T);
   %ERR_B1(T)=ERR_B(1,1,T);
   Area_b1_est=A*Area_e1;
   Area_b2_est=A*Area_e2;
   Area_b3_est=A*Area_e3;
   theta1(t)=acosd(dot(Area_b1_est,Area_b1)/(norm(Area_b1_est)*norm(Area_b1)));
   theta2(t)=acosd(dot(Area_b2_est,Area_b2)/(norm(Area_b2_est)*norm(Area_b2)));
   theta3(t)=acosd(dot(Area_b3_est,Area_b3)/(norm(Area_b3_est)*norm(Area_b3)));
   Area_ESTIMATED(:,T)=Area_b1_est;
   if T>1000
       RMS_theta=RMS_theta+theta1(t)^2;
   end
   sigma_3_dtheta_r(T)=3*std(Dtheta_roll);
   sigma_3_minus_dtheta_r(T)=-3*std(Dtheta_roll);
   sigma_3_dtheta_p(T)=3*std(Dtheta_pitch);
   sigma_3_minus_dtheta_p(T)=-3*std(Dtheta_pitch);
   sigma_3_dtheta_y(T)=3*std(Dtheta_yaw);
   sigma_3_minus_dtheta_y(T)=-3*std(Dtheta_yaw);
   sigma_3_B1(T)=3*std(B1_err1);
   sigma_3_minus_B1(T)=-3*std(B1_err1);
   sigma_3_B2(T)=3*std(B1_err1);
   sigma_3_minus_B2(T)=-3*std(B1_err2);
   sigma_3_B3(T)=3*std(B1_err1);
   sigma_3_minus_B3(T)=-3*std(B1_err3);
   T=T+1;
end
RMS_err(alpha)=sqrt(RMS_theta/5000);
alpha=alpha+1;
end
%True_RMS=sum(RMS_err)/100;
%THETA_ERR
figure(1)
hold on
plot(time,Dtheta_roll);
plot(time,sigma_3_dtheta_r,'r');
plot(time,sigma_3_minus_dtheta_r,'r');
hold off
figure(2)
hold on
plot(time,Dtheta_pitch);
plot(time,sigma_3_dtheta_p,'r');
plot(time,sigma_3_minus_dtheta_p,'r');
hold off
figure(3)
hold on
plot(time,Dtheta_yaw);

plot(time,sigma_3_dtheta_y,'r');
plot(time,sigma_3_minus_dtheta_y,'r');
hold off
%%%%%%%%Bias err
figure(4)
hold on
plot(time,B1_err1);
plot(time,sigma_3_B1,'r');
plot(time,sigma_3_minus_B1,'r');
hold off
figure(5)
hold on
plot(time,B1_err2);
plot(time,sigma_3_B2,'r');
plot(time,sigma_3_minus_B2,'r');
hold off
figure(6)
hold on
plot(time,B1_err3);
plot(time,sigma_3_B3,'r');
plot(time,sigma_3_minus_B3,'r');
hold off
