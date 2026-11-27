% photodiode_coverage_main.m
% VERBATIM transcription of PDR_Second_Draft_ADCS.pdf, Appendix 8.4.1 Photodiode Coverage - Main function (pages 61-62).
% Source: General/I - Start Here/PDR_Second_Draft_ADCS.pdf
% Only changes: page numbers removed, lines that the PDF wrapped re-joined.
% Nothing was fixed or cleaned up -- bugs in the original are preserved on purpose.

iter = size(M) ;
iter = iter(1) ;

 Po    = [ 26 , -15 ;
            0 , 30 ;
          -26 , -15 ;
         -154 , -15 ;
          180 , 30 ;
          154 , -15 ;

         64 , -15 ;
        126 , -15 ;
         90 , 30 ;
       -126 , -15 ;
        -64 , -15 ;
        -90 , 30 ;
          0 , 90 ;
          0 , -90 ;
       ] ;

 P = AEtoXYZ(Po) ;
 h = 140 ;
 T = SS_fov(M,P,h) ;

 T1 = zeros(iter,3) ;
 T2 = zeros(iter,3) ;
 T3 = zeros(iter,3) ;
 T4 = zeros(iter,3) ;

 for i = 1:iter
     if T(i,4) == 1
         T1(i,:) = T(i,1:3) ;
     end
     if T(i,4) == 2
         T2(i,:) = T(i,1:3) ;
     end
     if T(i,4) == 3
        T3(i,:) = T(i,1:3) ;
     end
     if T(i,4) >= 4
        T4(i,:) = T(i,1:3) ;
     end
 end

 [To1x,To1y] = XYZtoAE(T1,iter) ;
 [To2x,To2y] = XYZtoAE(T2,iter) ;
 [To3x,To3y] = XYZtoAE(T3,iter) ;
 [To4x,To4y] = XYZtoAE(T4,iter) ;

 hold on

 % o -1 + - 2 d >= 3    <- [transcriber note] this line is a plot-legend caption that the PDF
 %                          rendered inline; it is not MATLAB code (it would not parse). Kept as a comment.
 plot(To1x,To1y,'o') ;
 plot(To2x,To2y,'+') ;
 plot(To3x,To3y,'d') ;
 plot(To4x,To4y,'h') ;

 hold off
