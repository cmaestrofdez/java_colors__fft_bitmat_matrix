// Copyright (C) 2025 cmf
// 
// This file is part of java_colors__fft_bitmat_matrix.
// 
// java_colors__fft_bitmat_matrix is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
// 
// java_colors__fft_bitmat_matrix is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
// 
// You should have received a copy of the GNU General Public License
// along with java_colors__fft_bitmat_matrix.  If not, see <https://www.gnu.org/licenses/>.


package cmf.colors;

import java.util.function.Function;
import cmf.colors.Bitmap;;
enum COLOR_MODEL{
    COLOR_MODEL_RGBModel_HSV, 
    COLOR_MODEL_RGBModel,
    COLOR_MODEL_GRAYSCALE,
}
class ColorBase {

    float Clamp(float x ,float low, float high){
        if(x<low){
            return low ;
        }else if(x> high){
            return high;
        }else{
            return x;
        }

    }
    void Clamp2D(float low, float high){
        this.c0 = Clamp(this.c0, low, high);
        this.c1 = Clamp(this.c1, low, high);
        this.c2 = Clamp(this.c2, low, high);
    }







    static ColorBase colorBaseMAX_FLT  = new ColorBase(Float.MAX_VALUE ,Float.MAX_VALUE , Float.MAX_VALUE );
    static ColorBase colorBaseMIN_FLT  = new ColorBase(Float.MIN_VALUE ,Float.MIN_VALUE , Float.MIN_VALUE );
    static ColorBase madd(ColorBase a, ColorBase b, float c ){
        ColorBase cret  = new ColorBase();
        cret.c0=  a.c0*b.c0 + c;
        cret.c1= a.c1*b.c1 + c;
        cret.c2= a.c2*b.c2 +c ;
        return  cret;
    }
    static ColorBase madd(ColorBase a, ColorBase b, ColorBase c ){
        ColorBase cret  = new ColorBase();
        cret.c0=  a.c0*b.c0 + c.c0;
        cret.c1= a.c1*b.c1 + c.c1;
        cret.c2= a.c2*b.c2 +c.c2 ;
        return  cret;
    }
    static ColorBase abs(ColorBase a ){
        
        ;
        
        ColorBase cret  = new ColorBase(Math.abs(a.c0), 
            Math.abs(a.c1),
                Math.abs(a.c2)
        
        );
        

        return  cret;
    }
    // return 
    static ColorBase multbyscalar( ColorBase b, float c ){
        ColorBase cret  = new ColorBase();
        cret.c0=  b.c0 * c;
        cret.c1= b.c1 * c;
        cret.c2= b.c2 *c ;

        return  cret;
    }
    static ColorBase divbyscalar( final ColorBase b, float c ){
        ColorBase cret  = new ColorBase();
        cret.c0=  b.c0 / c;
        cret.c1= b.c1 /c;
        cret.c2= b.c2 /c ;

        return  cret;
    }
    static ColorBase add( ColorBase a, ColorBase b){
        ColorBase cret  = new ColorBase();
        cret.c0=  a.c0+b.c0 ;
        cret.c1= a.c1+b.c1 ;
        cret.c2= a.c2+b.c2 ;

        return  cret;
    }
    static ColorBase subst( ColorBase a, ColorBase b){
        ColorBase cret  = new ColorBase();
        cret.c0=  a.c0-b.c0 ;
        cret.c1= a.c1-b.c1 ;
        cret.c2= a.c2-b.c2 ;

        return  cret;
    }
    // a/b
    static ColorBase division( ColorBase a, ColorBase b){
        ColorBase cret  = new ColorBase();
        cret.c0=  a.c0/b.c0 ;
        cret.c1= a.c1/b.c1 ;
        cret.c2= a.c2/b.c2 ;

        return  cret;
    }
    static ColorBase Max( ColorBase a, ColorBase b){
        ColorBase cret  = new ColorBase();
        cret.c0=  Math.max(a.c0, b.c0);
        cret.c1=  Math.max(a.c1, b.c1);
        cret.c2=  Math.max(a.c2, b.c2);

        return  cret;
    }
    static ColorBase Min( ColorBase a, ColorBase b){
        ColorBase cret  = new ColorBase();
        cret.c0=  Math.min(a.c0, b.c0);
        cret.c1=  Math.min(a.c1, b.c1);
        cret.c2=  Math.min(a.c2, b.c2);

        return  cret;
    }
    static ColorBase ChangeLum( ColorBase a, float Lnew, float Lold){
        ColorBase cret  = new ColorBase();
        a  = ColorBase.multbyscalar(a, Lnew);
        a = ColorBase.divbyscalar(a, Lold);

        return  a;
    }

 
        
    


    float c0, c1, c2;
    COLOR_MODEL colorModel;
    ColorBase() {
        this.c0 = 0;
        this.c1 = 0;
        this.c2 = 0;
    }
    ColorBase(float c) {
        this.c0 = c;
        this.c1 = c;
        this.c2 = c;
    }
    ColorBase(float c0, COLOR_MODEL colorModel) {
        this.c0 = c0;
        this.colorModel  = colorModel;
        
    }

    ColorBase(float c0, float c1, float c2) {
        this.c0 = c0;
        this.c1 = c1;
        this.c2 = c2;
    }
    ColorBase(float c0, float c1, float c2, COLOR_MODEL colorModel) {
        this.c0 = c0;
        this.c1 = c1;
        this.c2 = c2;
        this.colorModel  = colorModel;

    }
    void print(){
        // System.out.println(" " + this.c0 + " " +  this.c1 + " " + this.c2+ " " );;
        System.out.printf("%.2f   %.2f   %.2f\n" , this.c0 ,  this.c1, this.c2);;
        
    }
      /*
    return value is a instance of ColorBase .compnentss are:
        c0 : Lstart
        c1 : ustart
        c2 : vstart
    */
    float getLstart_Luv(){
        return  c0;
    }
    float getustart(){
        return  c1;
    }
    float getvstart(){
        return  c2;
    }

    float getCIELCH_LStart(){
        return c0;
    }
    float getCIELCH_ChormaStart(){
        return c1;
    }
    float getCIELCH_HueStart(){
        return c2;
    }
    float getHSV_H(){
        if(colorModel==COLOR_MODEL.COLOR_MODEL_RGBModel_HSV){
            return c0;    
        }
        return -1;
        
    }
    float getHSV_S(){
        if(colorModel==COLOR_MODEL.COLOR_MODEL_RGBModel_HSV){
            return c1;    
        }
        return -1;
    }
    float getHSV_V(){
        if(colorModel==COLOR_MODEL.COLOR_MODEL_RGBModel_HSV){
            return c2;    
        }
        return -1;
    }
    ColorBase  LumColor(){
        float Y =( this.c0*0.2126f +  this.c1*0.7152f+this.c2*0.0722f );
        
        
        Y=Clamp(Y,0, 1.f);
        return new ColorBase(Y, Y, Y);

    }
    float Lum(){
        float Y =( this.c0*0.2126f +  this.c1*0.7152f+this.c2*0.0722f );
        
        
        Y=Clamp(Y,0, 1.f);
        return Y;

    }

}

class ColorXYZ {
    float X, Y, Z;
    float _Yn;

    ColorXYZ() {
    }

    ColorXYZ(float X, float Y, float Z) {
        this.X = X;
        this.Y = Y;
        this.Z = Z;
    }
    ColorXYZ(float X, float Y, float Z, float Yn) {
        this.X = X;
        this.Y = Y;
        this.Z = Z;
        this._Yn = Yn;
    }


    ColorXYZ normalize() {
        float sum = X + Y + Z;
        float invSum = 1.f / sum;
        return new ColorXYZ(this.X * invSum, this.Y * invSum, this.Z * invSum);
    }

}

class ColorSpace {

    static class ColorSpaceTrafo {
        float[] xyztorgb;
        float[] rgbtoxyz;
        int[] GGAMMA;

        int[] UNGGAMMA;
        float[] fGGAMMA;
        float[] fUNGGAMMA;
        float breakPoint;
        float slope;
        float slopeMatch;
        float gamma;
        float offset;

        float Yn, Zn, Xn;

        void InitMemTables() {
            this.GGAMMA = new int[255];
            this.UNGGAMMA = new int[255];
            this.fGGAMMA = new float[255];
            this.fUNGGAMMA = new float[255];
        }

        ColorSpaceTrafo() {
            xyztorgb = new float[9];
            rgbtoxyz = new float[9];
            this.InitMemTables();
        }

        ColorSpaceTrafo(float[] xyztorgb, float[] rgbtoxyz) {
            this.rgbtoxyz = rgbtoxyz;
            this.xyztorgb = xyztorgb;
            this.InitMemTables();
            ;

        }

    }












    // ColorXYZ  normXYZ = normalizeColorXYZ(oldXYZ);
    //     denormalizeColorXYZ(normXYZ);
    static ColorXYZ   normalizeColorXYZ(ColorXYZ xyzNormalizedByY){
        float normalizeWithePointx = xyzNormalizedByY.X / (xyzNormalizedByY.Y) * 100;
        float normalizeWithePointy = 100.f;
        float normalizeWithePointz = xyzNormalizedByY.Z / (xyzNormalizedByY.Y) * 100;
        return new ColorXYZ(normalizeWithePointx, normalizeWithePointy, normalizeWithePointz, xyzNormalizedByY.Y);
    }
    static  ColorXYZ  denormalizeColorXYZ(ColorXYZ normalizedXYZ){
        float denormNormX = normalizedXYZ.X *normalizedXYZ._Yn /100.f;
        float denormNormY =   normalizedXYZ._Yn ;
        float denormNormZ =   normalizedXYZ.Z * normalizedXYZ._Yn /100.f;
        return new ColorXYZ(denormNormX, denormNormY, denormNormZ);

    }






    /*

    https://en.wikipedia.org/wiki/HSL_and_HSV#HSL_to_RGB
    https://gist.github.com/yoggy/8999625
    RGB(0, 255)->HSV H=(0,180degress)S=(0,100%)V(0, 100%)
    RGB(0, 255)->HSV H=(0,180degress)S=(0,255)V(0, 255)
    c0 = hue, 
    c1 = saturation, 
    c2 = value


    */



    static ColorBase RGBtoHSV(ColorBase rgbcolor) {
        float r =  rgbcolor.c0/255.f;
        float g =  rgbcolor.c1/255.f;
        float b =  rgbcolor.c2/255.f;
        float Cmax = Math.max(r, Math.max(g, b)) ;
        float Cmin = Math.min(r, Math.min(g, b)) ;
        float delta = Cmax - Cmin;
        float h ,s, v ;
        v = Cmax;
        if(Cmax==0){
            s = 0 ;
            h = 0;

        }else if(delta ==0){
            h = 0;
            s = 0;
        }
        else  {
            s = delta / Cmax;
            if(Cmax == r){
                h = 60 * ((g - b) / delta) + 0;
            }else if(Cmax == g){
                h = 60 * ((b - r) / delta) + 120;
            }else{
                h = 60 * ((r - g) / delta) + 240;
            }
            
        }
        if (h < 0) h += 360.0f;
        h = h/2;
        s=s*255.f;
        v=v*255.f;

        return  new ColorBase(h,s,v, COLOR_MODEL.COLOR_MODEL_RGBModel_HSV);

    }
    // HSV to RGB https://stackoverflow.com/questions/3018313/algorithm-to-convert-rgb-to-hsv-and-hsv-to-rgb-in-range-0-255-for-both
    // https://gist.github.com/yoggy/8999625


    static ColorBase HSVtoRGB(ColorBase rgbcolor) {
        float r = 0;
        float g = 0;
        float b = 0;
        
        float h =  rgbcolor.getHSV_H()*   2.0f; // 0-360
        float s = rgbcolor.getHSV_S()/ 255.0f; // 0.0-1.0
        float v = rgbcolor.getHSV_V() / 255.0f; // 0.0-1.0

        int ih  = (int)(h/60.f)%6;
        float f  = (h / 60.0f) - ih;
        float p  = v * (1.0f - s);
        float q  = v * (1.0f - s * f);
        float t  = v * (1.0f - s * (1.0f - f));
    
        switch(ih) {
            case 0: {r = v ; g = t ;  b = p; break;}
            case 1: {r = q; g = v; b = p; break;}
            case 2: {r = p; g = v; b = t; break;}
            case 3: {r = p; g = q; b = v; break;}
            case 4: {r = t; g = p; b = v; break;}
            case 5: {r = v; g = p; b = q; break;}
        }

        r*=255.f;
        g*=255.f;
        b*=255.f;
        

        return  new ColorBase(r, g, b, COLOR_MODEL.COLOR_MODEL_RGBModel_HSV);

    }

    static void TEST_RGBtoHSV()  throws Exception{
        ColorBase a=  new ColorBase(255, 255, 255);
        ColorBase colorBaseHSV  = RGBtoHSV(a);
        ColorBase b = HSVtoRGB(colorBaseHSV);
        if(!(a.c0 == b.c0 && a.c1 == b.c1 && a.c2 == b.c2  )){
            throw new Exception();
        }
        a = new ColorBase(0, 255, 255);
         colorBaseHSV  = RGBtoHSV(a);
         b = HSVtoRGB(colorBaseHSV);
         if(!(a.c0 == b.c0 && a.c1 == b.c1 && a.c2 == b.c2  )){
            throw new Exception();
        }
        a = new ColorBase(10, 255, 255);
        colorBaseHSV  = RGBtoHSV(a);
        b = HSVtoRGB(colorBaseHSV);
        if(!(a.c0 == b.c0 && a.c1 == b.c1 && a.c2 == b.c2  )){
           // throw new Exception();
       }
       a = new ColorBase(30, 255, 255);
        colorBaseHSV  = RGBtoHSV(a);
        b = HSVtoRGB(colorBaseHSV);
        if(!(a.c0 == b.c0 && a.c1 == b.c1 && a.c2 == b.c2  )){
           // throw new Exception();
       }
       a = new ColorBase(30, 55, 255);
        colorBaseHSV  = RGBtoHSV(a);
        b = HSVtoRGB(colorBaseHSV);
        if(!(a.c0 == b.c0 && a.c1 == b.c1 && a.c2 == b.c2  )){
           // throw new Exception();
       }



    }








     /*
    https://github.com/hvalidi/ColorMine/blob/master/ColorMine/ColorSpaces/Conversions/LchConverter.cs
http://www.brucelindbloom.com/index.html?Eqn_Lab_to_LCH.html
Lstart = c0
ChromaStart = c1
H = c2

    */
    static ColorBase CIELUVtoCIELCH(ColorBase luv, ColorSpaceTrafo trafo) {
        float ChromaStart =  (float)Math.sqrt((luv.getustart()*luv.getustart() + luv.getvstart()*luv.getvstart()));
         float huestart = (float)Math.atan2(luv.getustart(), luv.getustart());
         if(huestart<0){
             huestart+=2.f*Math.PI;
         }
         return new ColorBase(luv.getLstart_Luv(),  ChromaStart, huestart);

  }
  /*
Lstart = c0
u = c1
v = c2

  */
  
  static ColorBase CIELCHtoCIELUV(ColorBase colorCIELCH, ColorSpaceTrafo trafo) {
          float ustart = (float) Math.cos(colorCIELCH.getCIELCH_ChormaStart());
          float vstart = (float)Math.sin(colorCIELCH.getCIELCH_ChormaStart());
         return new ColorBase(colorCIELCH.getLstart_Luv(),  ustart, vstart);

  }
    /*
    return value is a instance of ColorBase .compnentss are:
        c0 : Lstart
        c1 : ustart
        c2 : vstart
    */



    static ColorBase XYZtoCIELUV(ColorXYZ xyzNormalizedByY, ColorSpaceTrafo trafo) {
        trafo.Xn = 94.811f;
        trafo.Yn = 100.f;
        trafo.Zn = 107.304f;
        float uprime = 4.f*xyzNormalizedByY.X/(xyzNormalizedByY.X+15*xyzNormalizedByY.Y+3*xyzNormalizedByY.Z);
        float vprime = 9.f*xyzNormalizedByY.Y/(xyzNormalizedByY.X+15*xyzNormalizedByY.Y+3*xyzNormalizedByY.Z);
        float un_prime = 4.f*trafo.Xn/(trafo.Xn+15*trafo.Yn+3*trafo.Zn);
        float vn_prime = 9.f*trafo.Yn/(trafo.Xn+15*trafo.Yn+3*trafo.Zn);

        float ct = (float) Math.pow((6.0f / 29.0f), 3.f);
        float Lstart = 0;
        float ratY = xyzNormalizedByY.Y / trafo.Yn;
        if(xyzNormalizedByY.Y / trafo.Yn<= ct){
            float coef = (float) Math.pow((29.0f/3.f), 3.f);;
             Lstart =ratY *coef;
        }else if(xyzNormalizedByY.Y / trafo.Yn>ct){
            float coef = (float) Math.pow(ratY, 1. / 3.0);
            Lstart = 116.f*coef-16.f;
        }
        float ustart = 13.f*Lstart *(uprime - un_prime);
        float vstart = 13.f*Lstart *(vprime - vn_prime);

        
        
        return new ColorBase(Lstart, ustart, vstart);
    }

   
    static ColorXYZ CIELUVtoXYZ(ColorBase luv, ColorSpaceTrafo trafo) {
        float xx =  9*luv.c1/(6.f*luv.c1-16.f*luv.c2+12.f);
        float yy =  9*luv.c2/(6.f*luv.c1-16.f*luv.c2+12.f);
        trafo.Xn = 94.811f;
        trafo.Yn = 100.f;
        trafo.Zn = 107.304f;
        float un_prime = 4.f*trafo.Xn/(trafo.Xn+15*trafo.Yn+3*trafo.Zn);
        float vn_prime = 9.f*trafo.Yn/(trafo.Xn+15*trafo.Yn+3*trafo.Zn);
        float uprime = luv.getustart() / (13.f*luv.getLstart_Luv()) + un_prime;
        float vprime = luv.getvstart() / (13.f*luv.getLstart_Luv()) + vn_prime;
        float Y = 0;
        if(luv.getLstart_Luv()<=8.f){
            float coef = (float) Math.pow((3.0f/29.f), 3.f);;
            Y = trafo.Yn * luv.getLstart_Luv()*coef;
        }else{//luv.getLstart_Luv()>8.f
            float coef =  (luv.getLstart_Luv()+16.f)/116.f;
            float coefPower = (coef*coef)*coef;
            Y =  coefPower*trafo.Yn;            
        }

        float X = Y*(9.f*uprime)/(4.f*vprime);
        float Zcoef = (12.f-3*uprime-20.f*vprime/4.f*vprime);
        float Z = Y*Zcoef;


        return new ColorXYZ(X, Y, Z);
    }
    


















    static float CIE_LAB_Inv_f(float x) {
        float delta = 0.008856f;
        float r = 0;
        if (x > delta) {
            r = (x * x) * x;
        } else {
            r = 3 * (delta * delta) * (x - 4.f / 29.f);
        }

        return r;
    }

    static float CIE_LAB_f(float x) {
        float term1 = .137931034483f; // 4/29;
        float term0 = 3.89351851852f; // 1/6(29/6)^2\frac{1}{6}\left(\frac{29}{6}\right)^2
        float ct = (float) Math.pow((6.0f / 29.0f), 3.f);
        if (x > ct) {
            x = (float) Math.pow(x, 1. / 3.0);
        } else {
            x = 7.787f * x + (16.f / 116.f);

        }
        return x;

    }

    /*
     * tje xyz is a normalized value for expample: [10,10,10] that is a relsult of
     * divided by xyz.X/xyz.Y * 100 ;
     * 
     */
    static ColorBase XYZtoCIELAB(ColorXYZ xyzNormalizedByY, ColorSpaceTrafo trafo) {

        trafo.Xn = 94.811f;
        trafo.Yn = 100.f;
        trafo.Zn = 107.304f;

        // normalize to y
        float normalizeWithePointx = xyzNormalizedByY.X / (xyzNormalizedByY.Y) * 100;
        float normalizeWithePointy = 100.f;
        float normalizeWithePointz = xyzNormalizedByY.Z / (xyzNormalizedByY.Y) * 100;
        
        float denormNormX = normalizeWithePointx * xyzNormalizedByY.Y /100.f;
        float denormNormY =   xyzNormalizedByY.Y ;
        float denormNormZ =   normalizeWithePointz * xyzNormalizedByY.Y /100.f;



        normalizeWithePointx = 25;
        normalizeWithePointy = 10;
        normalizeWithePointz = 10;

        float fx = CIE_LAB_f(normalizeWithePointx / trafo.Xn);
        float fy = CIE_LAB_f(normalizeWithePointy / trafo.Yn);
        float fz = CIE_LAB_f(normalizeWithePointz / trafo.Zn);
        float Lstart = 116.f * CIE_LAB_f(normalizeWithePointy / trafo.Yn) - 16.f;
        float astart = 500.f * (fx - fy);
        float bstart = 200.f * (fy - fz);

        return new ColorBase(Lstart, astart, bstart);

    }

    /*
     color.c0 = L;
     color.c1 = a;
     color.c2 = b;
    */
    static ColorXYZ CIELAB2XYZ(ColorBase lab, ColorSpaceTrafo trafo) {
        trafo.Xn = 94.811f;
        trafo.Yn = 100.f;
        trafo.Zn = 107.304f;
        float r0 = (lab.c0 + 16.f) / 116.f + lab.c1 / 500.f;
        float r1 = (lab.c0 + 16.f) / 116.f;
        float r2 = (lab.c0 + 16.f) / 116.f - lab.c2 / 200.f;
        float X = CIE_LAB_Inv_f(r0);
        float Y = CIE_LAB_Inv_f(r1);
        float Z =  CIE_LAB_Inv_f(r2);
        X *=  trafo.Xn;
        Y *=  trafo.Yn;
        Z *=  trafo.Zn;

        // float Lstart = 116.f*CIE_LAB_f(xyz.Y/trafo.Yn) -16.f;
        // float astart =500.f*(CIE_LAB_f(xyz.X/trafo.Xn)- CIE_LAB_f(xyz.Y/trafo.Yn) );
        // float bstart =200.f*(CIE_LAB_f(xyz.Y/trafo.Yn)- CIE_LAB_f(xyz.Z/trafo.Zn) );
        return new ColorXYZ(X, Y, Z);

    }

    ColorSpace() {

    }

    static ColorSpaceTrafo trafos;

    static void Init() {

        trafos = new ColorSpaceTrafo();
        InitGammaCorrection(2.4f, 0.00304f, 255, trafos);

        initColorSpace(0.6400f, 0.3300f, 0.3000f, 0.6000f, 0.1500f, 0.0600f, 0.31271f, 0.32902f);

    }

    /*
    
    */
    static void initColorSpace(float xRed, float yRed, float xGreen, float yGreen, float xBlue, float yBlue,
            float xWhite, float yWhite) {

        trafos.Xn = xWhite;
        trafos.Yn = yWhite;
        trafos.Zn = 1.f - (xWhite + yWhite);
        float xr = xRed;
        float yr = yRed;
        float zr = 1 - (xRed + yRed);
        float xg = xGreen;
        float yg = yGreen;
        float zg = 1 - (xGreen + yGreen);
        float xb = xBlue;
        float yb = yBlue;
        float zb = 1 - (xBlue + yBlue);

        float rx = (yg * zb) - (yb * zg);
        float ry = (xb * zg) - (xg * zb);
        float rz = (xg * yb) - (xb * yg);
        float gx = (yb * zr) - (yr * zb);
        float gy = (xr * zb) - (xb * zr);
        float gz = (xb * yr) - (xr * yb);
        float bx = (yr * zg) - (yg * zr);
        float by = (xg * zr) - (xr * zg);
        float bz = (xr * yg) - (xg * yr);

        float xw = xWhite;
        float yw = yWhite;
        float zw = 1 - (xWhite + yWhite);

        float rw = ((rx * xw) + (ry * yw) + (rz * zw)) / yw;
        float gw = ((gx * xw) + (gy * yw) + (gz * zw)) / yw;
        float bw = ((bx * xw) + (by * yw) + (bz * zw)) / yw;

        rx /= rw;
        ry /= rw;
        rz /= rw;

        gx /= gw;
        gy /= gw;
        gz /= gw;

        bx /= bw;
        by /= bw;
        bz /= bw;

        float[] xyztorgb = new float[] { rx, gx, bx, ry, gy, by, rz, gz, bz, };

        // compute inv matrix rgb->xyz
        float s = 1 / (rx * (gy * bz - by * gz) - ry * (gx * bz - bx * gz) + rz * (gx * by - bx * gy));
        float ixr = s * (gy * bz - gz * by);
        float ixg = s * (rz * by - ry * bz);
        float ixb = s * (ry * gz - rz * gy);

        float iyr = s * (gz * bx - gx * bz);
        float iyg = s * (rx * bz - rz * bx);
        float iyb = s * (rz * gx - rx * gz);

        float izr = s * (gx * by - gy * bx);
        float izg = s * (ry * bx - rx * by);
        float izb = s * (rx * gy - ry * gx);

        float[] rgbtoxyz = new float[] { ixr, ixg, ixb, iyr, iyg, iyb, izr, izg, izb, };

        // float r = (rx*X) + (ry*Y)+(rz*Z);
        // float g = (gx*X) + (gy*Y)+(gz*Z);
        // float b = (bx*X) + (by*Y)+(bz*Z);

        trafos.xyztorgb = xyztorgb;
        trafos.rgbtoxyz = rgbtoxyz;

    }

    static ColorBase toRGB(float X, float Y, float Z, ColorSpaceTrafo trafo) {

        float r = (trafo.xyztorgb[0] * X) + (trafo.xyztorgb[3] * Y) + (trafo.xyztorgb[6] * Z);
        float g = (trafo.xyztorgb[1] * X) + (trafo.xyztorgb[4] * Y) + (trafo.xyztorgb[7] * Z);
        float b = (trafo.xyztorgb[2] * X) + (trafo.xyztorgb[5] * Y) + (trafo.xyztorgb[8] * Z);

        float x = (trafo.rgbtoxyz[0] * r) + (trafo.rgbtoxyz[1] * g) + (trafo.rgbtoxyz[2] * b);
        float y = (trafo.rgbtoxyz[3] * r) + (trafo.rgbtoxyz[4] * g) + (trafo.rgbtoxyz[5] * b);
        float z = (trafo.rgbtoxyz[6] * r) + (trafo.rgbtoxyz[7] * g) + (trafo.rgbtoxyz[8] * b);

        boolean useLUTTable = true;
        if (useLUTTable) {
            int ir_buc = (int) (r * 255.f);
            int ig_buc = (int) (g * 255.f);
            int ib_buc = (int) (b * 255.f);
            float rr = trafo.fGGAMMA[ir_buc];
            float gr = trafo.fGGAMMA[ig_buc];
            float br = trafo.fGGAMMA[ib_buc];
        }
        float r_rr1 = correctGamma(r, trafo);
        float g_rr1 = correctGamma(g, trafo);
        float b_rr1 = correctGamma(b, trafo);
        return new ColorBase(r_rr1, g_rr1, b_rr1);

    }

    static ColorXYZ toXYZColor(float r, float g, float b, ColorSpaceTrafo trafo) {

        r = ungammaCorrect(r, trafo);
        g = ungammaCorrect(g, trafo);
        b = ungammaCorrect(b, trafo);
        float x = (trafo.rgbtoxyz[0] * r) + (trafo.rgbtoxyz[1] * g) + (trafo.rgbtoxyz[2] * b);
        float y = (trafo.rgbtoxyz[3] * r) + (trafo.rgbtoxyz[4] * g) + (trafo.rgbtoxyz[5] * b);
        float z = (trafo.rgbtoxyz[6] * r) + (trafo.rgbtoxyz[7] * g) + (trafo.rgbtoxyz[8] * b);
        return new ColorXYZ(x, y, z);
    }

    static ColorBase toRGBLinear(ColorXYZ XYZ, ColorSpaceTrafo trafo) {
        return toRGB(XYZ.X, XYZ.Y, XYZ.Z, trafo);
    }

    static ColorXYZ toXYZColor(ColorBase rgb, ColorSpaceTrafo trafo) {
        return toXYZColor(rgb.c0, rgb.c1, rgb.c2, trafo);
    }

    static float ungammaCorrect(float v, ColorSpaceTrafo trafo) {
        return ungammaCorrect(v, trafo.breakPoint, trafo.slope, trafo.slopeMatch, trafo.gamma, trafo.offset);
    }
    static int clamp(int x, int low, int high){
        if(x<low){
            return low;
        }else if(x>high){
            return high;
        }
        return x;

        

    } 
    static byte rgbtoLinear(byte b, ColorSpaceTrafo trafo) {
        //clamp

        int ibucket =  (int)(b&0xFF);
    
        ibucket  = clamp(ibucket-1, 0, 254);
        
        
        
        
        return (byte)trafo.UNGGAMMA[ibucket];
        
    }
    static  byte lineartoRgb(int b, ColorSpaceTrafo trafo) {
        //clamp

        int ibucket =  (int)(b&0xFF);
        
        ibucket  = clamp(ibucket-1, 0, 254);
        return (byte) trafo.GGAMMA[ibucket];
     
    }


    static float correctGamma(float v, ColorSpaceTrafo trafo) {
        return correctGamma(v, trafo.breakPoint, trafo.slope, trafo.slopeMatch, trafo.gamma, trafo.offset);
    }
    // Digital Video and HDTV Algorithms and Interfaces

    static float correctGamma(float v, float breakPoint, float slope, float slopeMatch, float gamma, float offset) {
        if (v < 0) {
            return 0;
        } else if (v > 1) {
            return 1;
        } else if (v <= breakPoint) {
            return slope * v;

        } else {
            float r = slopeMatch * (float) Math.pow((double) (v), 1. / gamma);
            r = r - offset;
            return r;
        }

    }

    static float ungammaCorrect(float v, float breakPoint, float slope, float slopeMatch, float gamma, float offset) {
        if (v <= 0)
            return 0;
        else if (v >= 1)
            return 1;
        else if (v <= breakPoint * slope)
            return v / slope;
        else
            return (float) Math.pow((v + offset) / slopeMatch, gamma);
    }

    static void InitGammaCorrection(float gamma, float breakPoint, int numGammaSamples, ColorSpaceTrafo trafo) {
        float slope;
        float slopeMatch;
        float offset;
        if (breakPoint > 0) {
            slope = 1 / (gamma / (float) Math.pow(breakPoint, 1 / gamma - 1) - gamma * breakPoint + breakPoint);
            slopeMatch = gamma * slope / (float) Math.pow(breakPoint, 1 / gamma - 1);
            offset = slopeMatch * (float) Math.pow(breakPoint, 1 / gamma) - slope * breakPoint;
        } else {
            slope = 1;
            slopeMatch = 1;
            offset = 0;
        }
        trafo.breakPoint = breakPoint;
        trafo.slope = slope;
        trafo.gamma = gamma;
        trafo.offset = offset;
        trafo.slopeMatch = slopeMatch;

        ;

        // prepare gamma curves

        for (int i = 0; i < numGammaSamples; i++) {
            float c = i / (float) numGammaSamples;
            float fff = correctGamma(c, breakPoint, slope, slopeMatch, gamma, offset);
            float ic = c * 255.f;
            trafo.fGGAMMA[i] = fff;
            trafo.fUNGGAMMA[i] = ungammaCorrect(c, breakPoint, slope, slopeMatch, gamma, offset);
            trafo.GGAMMA[i] = ((int) (correctGamma(c, breakPoint, slope, slopeMatch, gamma, offset) * 255 + 0.5f));
            trafo.UNGGAMMA[i] = ((int) (ungammaCorrect(c, breakPoint, slope, slopeMatch, gamma, offset) * 255 + 0.5f));
        }
        return;

    }

    static float correctGamma(float x, float[] fGAMMA_CURVE, int numGammaSamples) {
        assert (x >= 0.f && x <= 1.f);
        int icurrect = (int) (x * 255.f + .5f);
        // icurrent = icurrect&0xff;;
        float gg = fGAMMA_CURVE[icurrect];
        return x * gg;
    }

    static void TEST_XYZtoRGB() {
        Init();
        ColorXYZ XYZ = new ColorXYZ(0.25f, 0.40f, 0.10f);
        ColorBase rgb = toRGBLinear(XYZ, trafos);
        ColorXYZ oldXYZ = toXYZColor(rgb, trafos);

        oldXYZ = new ColorXYZ(0.31271f, 0.32902f, 1.f - (0.31271f + 0.32902f)); 
        boolean blabla = false;
        if(blabla){
            ColorXYZ  normXYZ = normalizeColorXYZ(oldXYZ);
            ColorXYZ   denormXYZ = denormalizeColorXYZ(normXYZ);
            ColorBase lab = XYZtoCIELAB(oldXYZ, trafos);
            ColorXYZ xyz = CIELAB2XYZ(lab, trafos);
        }
        if(!blabla){
            ColorXYZ  normXYZ = normalizeColorXYZ(oldXYZ);
            normXYZ = new ColorXYZ(95,100,108);
            ColorBase luv=XYZtoCIELUV(normXYZ, trafos);

            ColorXYZ xyzOriginal= CIELUVtoXYZ(luv, trafos);
            xyzOriginal.X+=1;

        }
        try{
            TEST_RGBtoHSV();
        }catch(Exception e){

        }

         


         

        return;
    }

}






















abstract class SpectralCurve {
    private static final int WAVELENGTH_MIN = 360;
    private static final int WAVELENGTH_MAX = 830;
    private static final double[] CIE_xbar = { 0.000129900000, 0.000232100000, 0.000414900000, 0.000741600000,
            0.001368000000, 0.002236000000, 0.004243000000, 0.007650000000, 0.014310000000, 0.023190000000,
            0.043510000000, 0.077630000000, 0.134380000000, 0.214770000000, 0.283900000000, 0.328500000000,
            0.348280000000, 0.348060000000, 0.336200000000, 0.318700000000, 0.290800000000, 0.251100000000,
            0.195360000000, 0.142100000000, 0.095640000000, 0.057950010000, 0.032010000000, 0.014700000000,
            0.004900000000, 0.002400000000, 0.009300000000, 0.029100000000, 0.063270000000, 0.109600000000,
            0.165500000000, 0.225749900000, 0.290400000000, 0.359700000000, 0.433449900000, 0.512050100000,
            0.594500000000, 0.678400000000, 0.762100000000, 0.842500000000, 0.916300000000, 0.978600000000,
            1.026300000000, 1.056700000000, 1.062200000000, 1.045600000000, 1.002600000000, 0.938400000000,
            0.854449900000, 0.751400000000, 0.642400000000, 0.541900000000, 0.447900000000, 0.360800000000,
            0.283500000000, 0.218700000000, 0.164900000000, 0.121200000000, 0.087400000000, 0.063600000000,
            0.046770000000, 0.032900000000, 0.022700000000, 0.015840000000, 0.011359160000, 0.008110916000,
            0.005790346000, 0.004106457000, 0.002899327000, 0.002049190000, 0.001439971000, 0.000999949300,
            0.000690078600, 0.000476021300, 0.000332301100, 0.000234826100, 0.000166150500, 0.000117413000,
            0.000083075270, 0.000058706520, 0.000041509940, 0.000029353260, 0.000020673830, 0.000014559770,
            0.000010253980, 0.000007221456, 0.000005085868, 0.000003581652, 0.000002522525, 0.000001776509,
            0.000001251141, };
    private static final double[] CIE_ybar = { 0.000003917000, 0.000006965000, 0.000012390000, 0.000022020000,
            0.000039000000, 0.000064000000, 0.000120000000, 0.000217000000, 0.000396000000, 0.000640000000,
            0.001210000000, 0.002180000000, 0.004000000000, 0.007300000000, 0.011600000000, 0.016840000000,
            0.023000000000, 0.029800000000, 0.038000000000, 0.048000000000, 0.060000000000, 0.073900000000,
            0.090980000000, 0.112600000000, 0.139020000000, 0.169300000000, 0.208020000000, 0.258600000000,
            0.323000000000, 0.407300000000, 0.503000000000, 0.608200000000, 0.710000000000, 0.793200000000,
            0.862000000000, 0.914850100000, 0.954000000000, 0.980300000000, 0.994950100000, 1.000000000000,
            0.995000000000, 0.978600000000, 0.952000000000, 0.915400000000, 0.870000000000, 0.816300000000,
            0.757000000000, 0.694900000000, 0.631000000000, 0.566800000000, 0.503000000000, 0.441200000000,
            0.381000000000, 0.321000000000, 0.265000000000, 0.217000000000, 0.175000000000, 0.138200000000,
            0.107000000000, 0.081600000000, 0.061000000000, 0.044580000000, 0.032000000000, 0.023200000000,
            0.017000000000, 0.011920000000, 0.008210000000, 0.005723000000, 0.004102000000, 0.002929000000,
            0.002091000000, 0.001484000000, 0.001047000000, 0.000740000000, 0.000520000000, 0.000361100000,
            0.000249200000, 0.000171900000, 0.000120000000, 0.000084800000, 0.000060000000, 0.000042400000,
            0.000030000000, 0.000021200000, 0.000014990000, 0.000010600000, 0.000007465700, 0.000005257800,
            0.000003702900, 0.000002607800, 0.000001836600, 0.000001293400, 0.000000910930, 0.000000641530,
            0.000000451810, };
    private static final double[] CIE_zbar = { 0.000606100000, 0.001086000000, 0.001946000000, 0.003486000000,
            0.006450001000, 0.010549990000, 0.020050010000, 0.036210000000, 0.067850010000, 0.110200000000,
            0.207400000000, 0.371300000000, 0.645600000000, 1.039050100000, 1.385600000000, 1.622960000000,
            1.747060000000, 1.782600000000, 1.772110000000, 1.744100000000, 1.669200000000, 1.528100000000,
            1.287640000000, 1.041900000000, 0.812950100000, 0.616200000000, 0.465180000000, 0.353300000000,
            0.272000000000, 0.212300000000, 0.158200000000, 0.111700000000, 0.078249990000, 0.057250010000,
            0.042160000000, 0.029840000000, 0.020300000000, 0.013400000000, 0.008749999000, 0.005749999000,
            0.003900000000, 0.002749999000, 0.002100000000, 0.001800000000, 0.001650001000, 0.001400000000,
            0.001100000000, 0.001000000000, 0.000800000000, 0.000600000000, 0.000340000000, 0.000240000000,
            0.000190000000, 0.000100000000, 0.000049999990, 0.000030000000, 0.000020000000, 0.000010000000,
            0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000,
            0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000,
            0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000,
            0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000,
            0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000,
            0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000, 0.000000000000,
            0.000000000000, };

    abstract float sample(float lambda);

    public ColorXYZ toXYZ() {

        float STEP_WAVELENGTH = (WAVELENGTH_MAX - WAVELENGTH_MIN) / (CIE_zbar.length - 1);
        float X = 0;
        float Y = 0;
        float Z = 0;

        int i = 0;
        for (float wl = WAVELENGTH_MIN; wl < WAVELENGTH_MAX; wl += STEP_WAVELENGTH) {

            float f = sample(wl);
            X += f * CIE_xbar[(int) i];
            Y += f * CIE_ybar[(int) i];
            Z += f * CIE_zbar[(int) i];
            i++;

        }
        X *= STEP_WAVELENGTH;
        Y *= STEP_WAVELENGTH;
        Z *= STEP_WAVELENGTH;
        System.out.println(X + " " + Y + " " + Z);
        return new ColorXYZ(X, Y, Z);
    }

}

class RegularCurve extends SpectralCurve {
    float lambdaMin;
    float lambdaMax;
    float[] spec;

    RegularCurve(float lambdaMin, float lambdaMax, float[] spec) {
        this.lambdaMax = lambdaMax;
        this.lambdaMin = lambdaMin;
        this.spec = spec;

    }

    @Override
    float sample(float lambda) {
        if (this.lambdaMin < lambda || this.lambdaMax > lambda) {
            return 0;
        }
        float x = (lambda - this.lambdaMin) / (this.lambdaMax - this.lambdaMin);
        float b0 = (int) x;
        float b1 = (int) (x + 1);
        float dt = x - b0;
        float a = spec[(int) b0];
        float b = spec[(int) b1];
        return a * (1 - dt) + b * dt;

    }

}

class IrregularSpectralCurve extends SpectralCurve {
    float lambdaMin;
    float lambdaMax;
    float[] spec;
    float[] amplitudes;

    IrregularSpectralCurve(float[] spec, float[] amplitudes) {
        assert (spec.length == amplitudes.length);
        this.spec = spec;
        this.amplitudes = amplitudes;
    }

    @Override
    float sample(float lambda) {
        if (lambda > amplitudes[amplitudes.length - 1]) {
            return spec[spec.length - 1];
        }
        if (lambda < amplitudes[0]) {
            return spec[0];
        }
        // binary search is better
        int li = 0;
        while (lambda >= amplitudes[li])
            li++;
        int l2 = Math.min(li + 1, amplitudes.length - 1);
        float wlmin = amplitudes[li];
        float wlmax = amplitudes[l2];
        float dwl = (lambda - wlmin) / (wlmax - wlmin);
        return spec[li] + (spec[l2] + spec[li]) * dwl;

    }

}

/*
 * SpectralCurve bb = new BlackBody(5000); float powerDen0 =
 * bb.sample(400)*1e-9f; float powerDen1 = bb.sample(500)*1e-9f; float
 * powerDen2= bb.sample(700)*1e-9f; float powerDen3= bb.sample(900)*1e-9f; float
 * powerDen5= bb.sample(1900)*1e-9f;
 */
class BlackBody extends SpectralCurve {
    float temperature;

    BlackBody(float temperature) {
        this.temperature = temperature;
    }

    @Override
    float sample(float lambda) {
        double wavelength = lambda * 1e-9;
        return (float) ((3.74183e-16 * Math.pow(wavelength, -5.0))
                / (Math.exp(1.4388e-2 / (wavelength * temperature)) - 1.0));
    }
}

public class Colors {

    public static void ColorTEST_MAIN() {
        ColorSpace.TEST_XYZtoRGB();

        // XYZtoRGB(0.25f, 0.40f ,0.10f, 0.6400f, 0.3300f, 0.3000f, 0.6000f, 0.1500f,
        // 0.0600f, 0.31271f, 0.32902f);
        // XYZtoRGB(0.25f, 0.40f ,0.10f, 0.3300f, 0.3000f, 0.6000f, 0.1500f, 0.0600f,
        // 0.31271f, 0.32902f);
        // SpectralCurve regular = new RegularCurve();
        // SpectralCurve bb = new BlackBody(6500);
        // ColorXYZ colorXYZ = bb.toXYZ();
        // ColorXYZ bbColor = colorXYZ.normalize();

        return;
    }
}