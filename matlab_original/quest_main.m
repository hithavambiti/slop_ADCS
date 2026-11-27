% quest_main.m
% VERBATIM transcription of PDR_Second_Draft_ADCS.pdf, Appendix 8.1 QUEST code (pages 53-54).
% Source: General/I - Start Here/PDR_Second_Draft_ADCS.pdf
% Only changes: page numbers removed, lines that the PDF wrapped re-joined.
% Nothing was fixed or cleaned up -- bugs in the original are preserved on purpose.

clc;

tic;
Area_b1=Area_Body(:,1);

a1=0.5;
a2=0.5;
M=1;
for alpha = 1:1:1000
sum_theta=0;
T=1;
del_t=1;
for t=1:del_t:600
%Measurement%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%ECI
e_r1=Magnetic_Field_ECI(:,T).*[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
r1=Magnetic_Field_ECI(:,T)+e_r1;
r1=r1/norm(r1);
e_r2=Sun_Intensity_Satellite(:,T).*[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
r2=Sun_Intensity_Satellite(:,T)+e_r2;
r2=r2/norm(r2);
%%BODY
e_b1=Magnetic_Field_Body(:,T).*[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
b1=Magnetic_Field_Body(:,T)+e_b1;
b1=b1/norm(b1);
e_b2=Sun_Intensity_Body(:,T).*[(2*rand-1)*0.001;(2*rand-1)*0.001;(2*rand-1)*0.001];
b2=Sun_Intensity_Body(:,T)+e_b2;
b2=b2/norm(b2);
%%%%%%%%%%%%%%%%%%%%%%%
B = (a1*b1*r1')+(a2*b2*r2'); %Attitude covariance matrix
I=[1,0,0;0,1,0;0,0,1];
z = [B(2,3)-B(3,2);B(3,1)-B(1,3);B(1,2)-B(2,1)];
S=B+B';
X=det(S)*inv(S);
k=trace(X);
mz=z(1)^2+z(2)^2+z(3)^2;
v2 = k-2*((trace(B))^2)-mz;
v3 = z'*S*z+det(S);
v4 = k*(-(trace(B)^2)-mz)+trace(B)^4+(trace(B)^2)*mz+trace(B)*(z'*S*z+det(S))-z'*S*S*z;
max=1;
for i=1:10
    f = (max^4)+v2*(max^2)-v3*(max)+v4;
    df = 4*(max^3)+2*v2*max-v3;
    max=max-(f/df);

end
rho = max + trace(B);
p=det(rho*I-S)*inv(rho*I-S);
l=p*z;
q1 = [l(1);l(2);l(3);det(rho*I-S)];
q = q1/norm(q1);                    %Optimum Quaternion
A=[q(4)^2+q(1)^2-q(2)^2-q(3)^2,2*(q(1)*q(2)-q(4)*q(3)),2*(q(4)*q(2)+q(1)*q(3));2*(q(4)*q(3)+q(1)*q(2)),q(4)^2-q(1)^2+q(2)^2-q(3)^2,2*(q(2)*q(3)-q(4)*q(1));2*(q(1)*q(3)-q(4)*q(2)),2*(q(4)*q(1)+q(2)*q(3)),q(4)^2-q(1)^2-q(2)^2+q(3)^2]';
Area_b1_est= A*Area(:,1,T);
theta(t)=acosd(dot(Area_b1_est,Area_b1)/(norm(Area_b1_est)*norm(Area_b1)));

time(T)=T;
if T>10
sum_theta=sum_theta+(theta(t))^2;
end
T=T+1;
end
av_theta=sqrt(sum_theta/590);
Av_thetaMat(M)=av_theta;
time_QUEST(M)=toc ;
M=M+1;
end
AVG_RMS=sum(Av_thetaMat)/1000;
%plot(time,theta);
