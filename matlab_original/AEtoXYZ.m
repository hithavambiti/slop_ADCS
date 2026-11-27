% AEtoXYZ.m
% VERBATIM transcription of PDR_Second_Draft_ADCS.pdf, Appendix 8.4.2 Supporting functions (pages 63).
% Source: General/I - Start Here/PDR_Second_Draft_ADCS.pdf
% Only changes: page numbers removed, lines that the PDF wrapped re-joined.
% Nothing was fixed or cleaned up -- bugs in the original are preserved on purpose.

function Photo = AEtoXYZ(P)

 % P   - Photodiode directions expressed in azimuth and elevation angles
 % Pho - Photodiode directions expressed in cartesian coordinates

 num = size(P) ;
 num = num(1) ;        % Calculates number of photodiodes

 Pho = zeros(num,3) ;

 for i = 1 : 1 : num

       A = P(i,1) ;   % Azimuth Angle
       E = P(i,2) ;   % Elevation Angle
       Pho(i,1) = cosd(E)*cosd(A) ;
       Pho(i,2) = cosd(E)*sind(A) ;
       Pho(i,3) = sind(E) ;
 end

 Photo = Pho ;
