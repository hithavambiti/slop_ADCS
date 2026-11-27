% SS_fov.m
% VERBATIM transcription of PDR_Second_Draft_ADCS.pdf, Appendix 8.4.2 Supporting functions (pages 64).
% Source: General/I - Start Here/PDR_Second_Draft_ADCS.pdf
% Only changes: page numbers removed, lines that the PDF wrapped re-joined.
% Nothing was fixed or cleaned up -- bugs in the original are preserved on purpose.

function Tally = SS_fov(A,B,h)

% Tally - Tallies the number of phodiodes looking at each direction
% A     - Matrix containing all the directions of the celestial sphere
% B     - Matrix containing the directions of each photodiode
% h     - Field of View of Photodiode

bound = cosd(h/2) ;        % Puts a constraint on photodiode FOV

dim = size(A) ;
dim = dim(1) ;           % Calculates number of directions

num = size(B) ;
num = num(1) ;           % Calculates number of photodides

Tly = zeros(dim,4) ;

for i = 1 : 1 : dim
    count = 0 ;
    for j = 1 : 1 : num
        val = dot(A(i,:),B(j,:)) ;
        mag = norm(A(i,:))*norm(B(j,:)) ;
        cos = val/mag ;
        if (cos >= bound) && (cos <= 1)
            count = count + 1 ;
            Tly(i,4) = count ;
        end
    end
    Tly(i,1:3) = A(i,:) ;
end

Tally = Tly ;
