% Just some plotting to show the apparently poopy doo-doo quality of orbit propagator

clear clc

p1 = csvread('report_OP_RK4.csv',1,0);
p2 = csvread('report_GMAT_RK4_dt1e0.csv',1,1);
p3 = csvread('report_STK.csv',1,1);
p3 = p3/1e6;

% for i = 100:86400
%     mag1(i) = norm(p3(i,1:3));
%     mag2(i) = 7000;
% %     
% %     mag11(i) = norm(p3(i,1:3));
% %     mag23(i) = norm(p2(i,1:3));
% %     w_gmat(i,:) = p3(i,4:6)./norm(p3(i,1:3));
% %     w_norm(i) = norm(w_gmat(i,:));
% end

% plot(w_norm)

% plot(mag1 - mag2)
% figure
% plot(mag11 - mag23)

for i = 1 : 86400
    err_x(i) = p3(i,1) - p2(i,1);
    err_y(i) = p3(i,2) - p2(i,2);
    err_z(i) = p3(i,3) - p2(i,3);
end

plot(err_x)
hold on
plot(err_y)
hold on
plot(err_z)
hold off

% count = 0;
% sum = 0;
% for i = 10:200
%     count = count + 1;
%     sum = sum + p4(i,6) - p4(i+1,6);
% end
% 
% sum/count

w_rad = 0.001078007612467;

% for j = 1:100
% phi = 0.02*j*pi;
phi = 0;

% for i = 0:86400
%     pos(i + 1,1:3) = [cos((w_rad*i) + phi),  sin((w_rad*i) + phi), 0];
% end
% pos = 7000*pos;
% 
% for i = 100 : 86400
%     err_x(i) = p6(i,1) - pos(i,1);
%     err_y(i) = p6(i,2) - pos(i,2);
%     err_z(i) = p6(i,3) - pos(i,3);
% end

% plot(err_x(:))
% hold on
% plot(err_y(:))
% hold on
% plot(err_z(:))

% plot(pos(:,1),pos(:,2))
% hold on
% plot(p6(:,1),p6(:,2))
% hold on
% plot(p5(:,1),p5(:,2))

% maxerr_x(j) = max(err_x);
% end

% plot(maxerr_x)
% % plot(pos(:,1),pos(:,2))
% hold off