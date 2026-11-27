% detumbling_wxB.m
% VERBATIM transcription of PDR_Second_Draft_ADCS.pdf, Appendix 8.3 Detumbling (w x B) code (pages 57-61).
% Source: General/I - Start Here/PDR_Second_Draft_ADCS.pdf
% Only changes: page numbers removed, lines that the PDF wrapped re-joined.
% Nothing was fixed or cleaned up -- bugs in the original are preserved on purpose.

J=[2190,-4.324,-1.884;-4.324,647,3.476;-1.884,3.476,2227]*10^-5 ;

Jmin=647*(10^-5) ;

Ang_vel(:,1)=[-0.2 0.25 0.2]' ;                    %initial angular velocity

q_init= [(1/2) (1/2) 0 (1/sqrt(2))]' ;             %initial quaternion

q_init = q_init/norm(q_init);

q(:,1) = q_init ;

R_Earth=6378000 ;

Altitude=600000 ;

mc_max = 0.3240680923 ;

mr_max = 0.3317726767 ;

m_Max    = [ mr_max ; mc_max ; mr_max ];

power_Max= [72.5 ; 481 ; 72.5]*10^-3 ;

I_Max       = power_Max/5 ;

G = 6.67428 * ( 10 ^ ( -11 ) ) ;

Mass_Earth = 5.972 * ( 10 ^ ( 24 ) ) ;

a=6978000 ;                     %semi major axis

i=97.8*pi/180 ;                 %inclination in radian

e=0.0000715 ;                   %eccentricity

v=0 ;                           %true anomaly=0 at the instant of deployment

w=pi ;                          %argument of perigee
o=337.5*pi/180 ;               %RAAN angle in radian

mu=sqrt(a^3/(G*Mass_Earth)) ;

Torb= 2*pi*mu ;

I=zeros(3,1) ;                                % Parameters for Magnetorquers

N_Coil = 500 ;

N_Rod = 8700 ;

Area_Coil = 0.007396 ;

Demag_Factor = 0.0056 ;

Relative_Permeability = 75000 ;

Core_Radius = 0.002 ;

C = ( Relative_Permeability - 1 ) / ( 1 + ( Demag_Factor * ( Relative_Permeability - 1 ) ) ) ;

C = C + 1 ;

KC = N_Coil * Area_Coil ;

KR = pi * ( Core_Radius ^ 2 ) * ( N_Rod ) * C ;

k = (4*pi*Jmin*(1+sin(i-(11.5*pi/180))))/Torb ;

B =zeros(3:1) ;

T = 0;

% T_samp= 0.05 ;

T_samp = .014;

R_Sat=zeros(3:1) ;

M=zeros(3:1) ;

M=zeros(3:1) ;

count= 0;

count_mag=0;

T_fin = 0 ;

% T_mag = [ 2 ; 20 ] ;

T_mag = [ 7 ; 72 ] ;

T_stop = [200,714] ;

%------------------------%Simulation Starts%----------------------------%

for T= 0 : T_samp : 11600

    if ((abs(Ang_vel(1,count+1)) <= .01) && (abs(Ang_vel(2,count+1)) <= .01) && (abs(Ang_vel(3,count+1)) <= .01))

         T_fin = T_fin + 1 ;

   else

         T_fin = 0 ;

   end

   if T_fin >= T_stop(2)

         break ;

   else

   count = count + 1 ;

   dy = decyear( [ 2019 , 3 , 21 , 3 , 28, T] ) ;       % Time when Simulation Starts

   n= 2*pi/Torb ;

   ma= n*T ;                                            %mean anomaly

    R_Sat(:,count)= position_eci(a,e,i,w,o,ma ) ;                 %position vector of satellite

   [lat(count), long(count)] = Lat_Long(R_Sat(:,count),T,0);

    B = wrldmagm(Altitude, lat(count), long(count), dy, '2015') ;       %gives the magnetic field vector in ECEF

   A_theta= ecef2eci(T) ;

    B_eci(:,count)= A_theta*B*10^-9 ;                                   % Converts magnetic field from ECEF to ECI

   Bq1 = B_eci(1,count) ;

   Bq2 = B_eci(2,count) ;

   Bq3 = B_eci(3,count) ;

   q_compl(:,count)        = [ -1; -1; -1; 1 ] .* q(:,count);

   q0 = q_compl(1,count) ;

   q1 = q_compl(2,count) ;

   q2 = q_compl(3,count) ;

   q3 = q_compl(4,count) ;

    B_eci_cross = [ 0, Bq3, -Bq2, Bq1 ; -Bq3, 0, Bq1, Bq2 ; Bq2, -Bq1, 0, Bq3 ; -Bq1,-Bq2, -Bq3, 0 ] ;

    qc_cross         = [ q3, q2, -q1, q0 ; -q2, q3, q0, q1 ; q1, -q0, q3, q2 ; -q0, -q1, -q2, q3 ] ;

      B_body_q(:,count)      = qc_cross*B_eci_cross*q(:,count) ;

      B_body(:,count)        = [ B_body_q(1,count) ; B_body_q(2,count) ; B_body_q(3,count) ] ;

      if mod(count-1,T_mag(1,1))==0

                count_mag=count_mag+1;

                B_body_m(:,count_mag)= B_body(:,count);

                Ang_vel_m(:,count_mag) = Ang_vel(:,count) ;

                b(:,count_mag)=(B_body(:,count_mag))/norm(B_body(:,count_mag)) ;

      end

      if count_mag>1

      b(:,count) = (B_body(:,count)/norm(B_body(:,count))) ;

      b_dot(:,count) = (b(:,count) - b(:,count-1))/T_samp ;

    m(:,count) = (k/norm(B_body_m(:,count_mag))) * cross(Ang_vel_m(:,count_mag),(B_body_m(:,count_mag)/norm(B_body_m(:,count_mag))));

%      m(:,count)    = (k/norm(B_body(:,count)))*b_dot(:,count) ;

%      m = min(m,m_Max) ;

      if abs(m(1,count)) > mr_max

            m(1,count) = sig(m(1,count))*mr_max ;

      end

      if abs(m(2,count)) > mc_max

            m(2,count) = sig(m(1,count))*mc_max ;

      end

      if abs(m(3,count)) > mr_max

            m(3,count) = sig(m(1,count))*mr_max ;

      end

      if mod(count-1,T_mag(1)) == 0

            m(:,count_mag) = zeros(3,1) ;

      end

      I(:,count) = [ m(1,count)/KR ; m(2,count)/KC ; m(3,count)/KR ] ;

    power(1,count)= abs(I(1,count))*5000 ;        % power supplied by the torquer along the three axes in mW

      power(2,count)=    abs(I(2,count))*5000 ;

      power(3,count)=    abs(I(3,count))*5000 ;

      L(:,count)    = cross(m(:,count),B_body(:,count)) ;

    [ Ang_vel(:,count+1),w_dot(:,count)] = Satellite_Rotation(Ang_vel(:,count),J,L(:,count),T_samp);

    [q( :, count+1)] =Quaternion_Dynamics(q(:,count),Ang_vel(:,count),w_dot(:,count),T_samp) ;      %finding the quaternion at next instant

      else

    [Ang_vel(:,count+1),w_dot] = Satellite_Rotation(Ang_vel(:,count),J,[0;0;0],T_samp);

    [q( :, count+1)] = Quaternion_Dynamics(q(:,count),Ang_vel(:,count),w_dot,T_samp) ;
%finding the quaternion at next instant

      end

      end

end
