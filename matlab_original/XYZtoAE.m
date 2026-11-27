% XYZtoAE.m
% VERBATIM transcription of PDR_Second_Draft_ADCS.pdf, Appendix 8.4.2 Supporting functions (pages 62-63).
% Source: General/I - Start Here/PDR_Second_Draft_ADCS.pdf
% Only changes: page numbers removed, lines that the PDF wrapped re-joined.
% Nothing was fixed or cleaned up -- bugs in the original are preserved on purpose.

function [X2] = XYZtoAE(M,v)
x= zeros(v,1);
x1= zeros(v,1);
y= zeros(v,1);
for i= 1:v

    if M(i,1)== 0

        if M(i,2) < 0
            x(i)= -90;
          else
              x(i)= 90;
          end
      else
      x(i)= atand( M(i,2)/ M(i,1));[1]
      end
      x1(i)= x(i);

      if M(i,1)<0
          if x1(i)<0
               x1(i)= 180 + x1(i);
          else
               x1(i)= -180 + x1(i);
          end

      end
      x1(i)= x1(i) ;

      y(i)= atand( M(i,3)/ ( M(i,1)^2 + M(i,2)^2)^0.5);

      if ((M(i,1) == 0) && (M(i,2) == 0) && (M(i,3) == 0))
          x1(i)= 0;
          y(i)=0;
      end

end

x2 = x1 ;
y2 = y ;

X2 = [ x2 , y2 ] ;
