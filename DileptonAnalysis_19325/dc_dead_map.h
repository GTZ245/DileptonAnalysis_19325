
bool DCdeadArea(float alpha, float phi, float board, float zed){
  
  if(phi > 1.5 && zed > 0) // DCE arm0 side0
    {     
        if(!(alpha < -0.48*board + 6.94 || alpha > -0.48*board + 7.38)) return true;
        else if(!(alpha > 0.34*board - 5.00 || alpha < 0.34*board - 5.34)) return true;
        else if(!(alpha > 0.34*board - 8.09 || alpha < 0.34*board - 8.79)) return true;
        else if(!(alpha < -0.48*board + 18.41 || alpha > -0.48*board + 19.11)) return true;
        else if(!(alpha < -0.48*board + 26.05 || alpha > -0.46*board + 26.06)) return true;
        else if(!(alpha < -0.46*board + 27.53 || alpha > -0.46*board + 29.34)) return true;
              
    }

    else if(phi > 1.5 && zed < 0) // DCE arm0 side1
    {     
        if(!(alpha > 0.34*board - 8.09 || alpha < 0.34*board - 8.79)) return true;
        else if(!(alpha < -0.48*board + 18.41 || alpha > -0.48*board + 19.11)) return true;
        else if(!(alpha < -0.46*board + 27.53 || alpha > -0.46*board + 29.34)) return true;
              
    }

    else if(phi < 1.5 && zed > 0) // DCW arm1 side0
    {     
        if(!(alpha < -0.3*board + 5.05 || alpha > -0.3*board + 5.40)) return true;
        else if(!(alpha < -0.3*board + 6.14 || alpha > -0.3*board + 6.44)) return true;
        else if(!(alpha < -0.3*board + 7.27 || alpha > -0.3*board + 7.61)) return true;
        else if(!(alpha < -0.3*board + 16.27 || alpha > -0.3*board + 16.62)) return true;
        else if(!(alpha < -0.3*board + 16.92 || alpha > -0.3*board + 17.18)) return true;

        else if(!(alpha > 0.49*board - 34.75 || alpha < 0.49*board - 36.70)) return true;
        else if(!(alpha > 0.49*board - 27.42 || alpha < 0.49*board - 27.92)) return true;
        else if(!(alpha > 0.49*board - 23.89 || alpha < 0.49*board - 24.82)) return true;
        else if(!(alpha > 0.49*board - 18.35 || alpha < 0.49*board - 20.21)) return true;
        else if(!(alpha > 0.49*board - 16.11 || alpha < 0.49*board - 16.83)) return true;
        else if(!(alpha > 0.49*board - 12.22 || alpha < 0.49*board - 12.80)) return true;
        else if(!(alpha > 0.49*board - 8.27 || alpha < 0.49*board - 8.84)) return true;

    }

    else if(phi < 1.5 && zed < 0) // DCW arm1 side1
    {
        if(!(alpha > 0.51*board - 36.26 || alpha < 0.51*board - 38.22)) return true;
        else if(!(alpha > 0.51*board - 28.07 || alpha < 0.51*board - 29.27)) return true;
        else if(!(alpha > 0.51*board - 25.06 || alpha < 0.51*board - 25.88)) return true;
        else if(!(alpha > 0.51*board - 19.19 || alpha < 0.51*board - 21.00)) return true;
        else if(!(alpha > 0.51*board - 17.99 || alpha < 0.51*board - 18.44)) return true;
        else if(!(alpha > 0.51*board - 16.94 || alpha < 0.51*board - 17.47)) return true;
        else if(!(alpha > 0.51*board - 12.73 || alpha < 0.51*board - 13.33)) return true;
        else if(!(alpha > 0.51*board - 4.54 || alpha < 0.51*board - 5.14)) return true;

        else if(!(alpha < -0.33*board + 6.83 || alpha > -0.33*board + 7.27)) return true;
        else if(!(alpha < -0.33*board + 7.85 || alpha > -0.33*board + 8.69)) return true;
    }

    // If ran till here, the region was not dead => return false
    return false;
}

