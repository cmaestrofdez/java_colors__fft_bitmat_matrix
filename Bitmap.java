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

import java.awt.Color;
import java.awt.image.BufferedImage;
import java.awt.image.ColorModel;
import java.awt.image.ComponentColorModel;
import java.awt.image.DataBuffer;
import java.awt.image.DataBufferByte;
import java.awt.image.Raster;
import java.awt.image.WritableRaster;
import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.File;
import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.FileReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStreamWriter;
import java.io.Writer;
import java.nio.charset.Charset;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.Map;
import java.util.function.Function;

import javax.imageio.ImageIO;

import cmf.colors.BitmapBase.ORIGIN_COORDS;
import cmf.colors.BitmapBase.WRAP_MODE;
import cmf.colors.Bitmap_R32G32B32.LightnessType;
import cmf.colors.TMO.DataTmo;
import cmf.colors.TMO.LogarithmicData;

enum ColorSpaceType {
    SRGBA_XYZ, SRGBA_XYZNormalizeY_xyzf32, SRGBA_XYZ_xyzf32, SRGBA_rgb8, SRGBA_rgbi32, SRGBA_rgbf32, RGBA_Luv,

};

interface BitmapIO {
    BitmapBase read(String filename) throws IOException;

    BitmapBase write(String filename, BitmapBase bitmap) throws IOException;

}

class SolveTiny{
    //https://es.mathworks.com/matlabcentral/fileexchange/63167-gauss-seidel-method-jacobi-method
    float  norm1(float[] a,  int n){
        float norm = 0;
        
        for(int i = 0; i < n; i++) {
           norm+=a[i];
        };
        return norm;

    }
    float[]  SolveGaussSeidel(float[][] A, int n, int m, float[] x, float[] b , int  numMaxIter, float tol){
        float newtol = 0;
        int niter=0;
        while(tol>newtol && niter<10){
            float [] xold =  x;
            
            for(int i = 0; i < n; i++){
                float sigma =0 ;    
                for(int j = 00; j < i; j++){
                    
                        float aij = A[i][j];
                        sigma = sigma+aij*xold[j] ;
                    
                }
                for(int j = i+1; j < n; j++){
                    
                        float aij = A[i][j];
                        sigma = sigma+aij*x[j] ;
                    
                }
                float aii = A[i][i];
                x[i]=(1.f/aii)*(b[i]-sigma);
            }
            niter++;
            newtol =  norm1(x, n);

        }
        return x;


    }
    void SolveJacoby(float[][] A, int n, int m, float[] x, float[] b , int  numMaxIter, float tol){
        float newtol = 0;
        int niter=0;
        while(tol>newtol && niter<10){
            float [] xold =  x;
            
            for(int i = 0; i < n; i++){
                float sigma =0 ;    
                for(int j = 00; j < n; j++){
                    if(i!=j) {
                        float aij = A[i][j];
                        sigma = sigma+aij*x[j] ;
                    }
                }
                float aii = A[i][i];
                x[i]=(1.f/aii)*(b[i]-sigma);
            }
            niter++;
            newtol =  norm1(x, n);

        }
        return ;
    }

    void TEST_SolveTiny(){
        float[][]A={
            
            {5    ,-2    , 3,     0},
            {-3     ,9     ,1    ,-2},
            {2    ,-1   , -7  ,   1},
            {4     ,3    ,-5    , 7},
        };
        int n =4;
        int m=4;
        int numMaxIter = 1;
        float[] x={0,0,0,0};
        float[] b={-1, 2, 3, 0.5f};
        float tol = 1e-5f;



        // float[] xsolJacobyt =  SolveJacoby(A, n, m, x, b, numMaxIter, tol);
        // float[] xsolGaussSeidel = SolveGaussSeidel(A, n, m, x, b, numMaxIter, tol);
    }
}



class Histogram{
    @FunctionalInterface
    interface HistogramFunction<F>{
        F apply(F x);
    }




    void createFunction(HistogramFunction<Float> f){
         for(int i = 0; i < this.nbuckets; i++){
             float x =  i / (float)( this.nbuckets);
             float fx =  f.apply(x);
             this.data[i] = fx;
         }
        this.normalize();
         this.cdf();
         

    }











     float  data[];
     int bucketMin;
     int bucketMax;
     int nbuckets;
     boolean isNormalize;
     int npixels ;
     float[] fcdf;
    void normalize(){

        float fnpixels= (float)this.nbuckets;
        for (int i =0 ; i<this.nbuckets ;  i++) {
            this.data[i]= this.data[i] /fnpixels;
        }
    }
    void   cdf(){
        this.fcdf  = new float[this.nbuckets+1];
        this.fcdf[0]=0.f;
        for (int i  = 1; i <=   this.nbuckets ; i++) {
            this.fcdf[i]+=this.fcdf[i-1]+this.data[i-1];
        }
        float total = this.fcdf[this.nbuckets ];
        for (int i  = 1; i <=   this.nbuckets ; i++) {
            this.fcdf[i]/=total;
        }
        
    }
    
    Histogram(int nbuckets, BitmapBase bitmap){
        this.npixels = bitmap.h*bitmap.w;
        this.isNormalize = false;
        this.nbuckets = nbuckets;
        data = new float[nbuckets];
        this.bucketMax = -1;
        this.bucketMin = -1;
        Arrays.fill(data, 0);
    }
    Histogram(int nbuckets){
        this.isNormalize = false;
        this.nbuckets = nbuckets;
        data = new float[nbuckets];
        this.bucketMax = -1;
        this.bucketMin = -1;
        Arrays.fill(data, 0);
    }
    void set(int ibucket, float value){
        this.data[ibucket]+=value;
    }
    void set(int ibucket){
        set(ibucket,1.f);
    }
    
    public int getBucketMax() {
        if( this.isNormalize){
            // "you can`t normalized, values   are  alreay normalized"
        }
        if(bucketMax==-1){
                for(int i = nbuckets-1; i>0; i--){
                    if(data[i]<0.000001f) continue;
                    bucketMax = i;
                    break;
                }
        }
        return bucketMax;
    }
    
    public int getBucketMin() {
        if( this.isNormalize){
            // "you can`t normalized, values   are  alreay normalized"
        }
        if(bucketMin==-1){
                for(int i = 0 ; i<nbuckets; i++){
                    if(data[i]<0.000001f) continue;
                    bucketMin = i;
                    break;
                }
        }
        return bucketMin;
    }
    
    Histogram  HistogramStretching( ){
        
        this.getBucketMax();
        this.getBucketMin();
        int nbuckets =  this.nbuckets;
        float fnbuckets =  (float)nbuckets;
        Histogram newhistogram  = new Histogram(this.nbuckets);
        int bmin =  this.getBucketMin();
        int bmax =  this.getBucketMax();
        for(int i = bmin; i<bmax ; i++ ){
            float ff = this.data[i];
            int num =(i -this.getBucketMin());
            int den = this.getBucketMax()-this.getBucketMin();
           float fnum =   (float)num;
           float fden =   (float)den;
           float r = fnum/fden;
            int  selectBuck =  (int )Math.floor(r* fnbuckets);

        

            int newbucket = 0;
             newhistogram.set(newbucket, ff);;
        }
        return newhistogram;


    }
    
}
abstract class BitmapBase {
    LightnessType lightnessType;
    float  Lmax;
    float  Lmin;
    enum BC{
        CLAMP, 
        WRAP,
        BLACK

    }


    enum WRAP_MODE{
        REPEAT, 
        CLAMP, 
        WRAP,
        BLACK
    }
    enum ORIGIN_COORDS{
        TOP_LEFT, 
        TOP_RIGHT, 
        BOTTOM_LEFT,
        BOTTOM_RIGHT,
    }
    byte[] pixels;
    ColorSpaceType colorSpaceType;

    int[] ipixels;
    int w;
    int h;
    int nChannels;

    BitmapBase() {
        lightnessType =  LightnessType.NOTYET;
        Lmax = Float.MIN_VALUE;
        Lmin = Float.MAX_VALUE;
    }
    // abstract void getPixel();

    public int getHeight() {
        return this.h;
    }

    public int getWidth() {
        return this.w;
    }

    public int getnChannels() {
        return this.nChannels;

    }

    public byte[] getBytes() {
        return this.pixels;
    }

    public abstract ColorBase getPixel(int x, int y);
    public abstract void setPixel(int x, int y,  ColorBase base) ;

}
@FunctionalInterface
interface Fill_1FunctionVoid<T> {
    public void apply(T t);
}
@FunctionalInterface
interface Fill_1Function<T, V> {
    public V apply(T t);
}
@FunctionalInterface
interface Fill_1FunctionColorBase<T,Color>{
    public Color apply(T t, Color c);
}
@FunctionalInterface
interface Fill_1FunctionColorBaseVoid<T,Color>{
    public void apply(T t, Color c);
}


@FunctionalInterface
interface Fill_2Function<T, U, V> {
    public V apply(T t, U u);
}

@FunctionalInterface
interface Fill_2DFunctionColorRGB<T, U, Color, V> {
    public Color apply(T t, U u, Color c);
}

class Vector2i{
    int x;
    int y;
    Vector2i(){}
    Vector2i(int x, int y){
         this.x = x;
         this.y = y;

    }
}

class Vector2<T>{
    T x;
    T y;
    Vector2(){}
    Vector2(T x, T y){
         this.x = x;
         this.y = y;

    }
}
class Vec2d extends Vector2<Double>{
    Vec2d(double x, double y){
        super(x, y);
    }

}



/*
Operation_2Function()
 for(iipxels){
    mult(i, 1)


 }
*/
@FunctionalInterface
interface Operation_1Function<I, F, V> {
    public V apply(I t, F u);
}



/*
    mult(x, y, .1)
    div(x, y, .1)
    sub()
    plus

    
*/
@FunctionalInterface
interface Operation_2D_FLOAT_Function<X, Y, F, V> {
    public V apply(X t, Y u, F c);
}
@FunctionalInterface
interface Operation_2D_FLOAT_Function_Color<X, Y, F, C> {
    public C apply(X t, Y u, F c);
}
@FunctionalInterface
interface Operation_2DFunction<X, Y, V> {
    public V apply(X x, Y y);
}

@FunctionalInterface
interface GeoOperation_2DFunction<X, Y, V> {
    public V apply(X t, Y u);
}
@FunctionalInterface
interface GeoOperation_2DFunctionV2i<X, Y, Pair> {
    public Pair apply(X t, Y u);
}
@FunctionalInterface
interface GeoOperation_Matrix2x2Function<A, B, C, D, I> {
    public I apply(A a, B b, C c, D d);
}
@FunctionalInterface
interface GeoOperation_Matrix3x2Function<
    A00, A01, A02, 
    A10, A11, A12,
    I> {
    public I apply(
            A00 a00, A01 a01, A02 a02, 
            A10 a10, A11 a11, A12 a12
    );
}
 
@FunctionalInterface
interface ForEach2Bitmaps2DFun_IntIntColorColorVoid<I>{
    public void  apply(I x,I y );
}

class Bitmap_R32G32B32 extends BitmapBase {

    float fpixels[];


    Bitmap_R32G32B32(int w, int h) {
        super();
        this.nChannels = 4;
        this.pixels = new byte[w * h * nChannels];

        this.ipixels = new int[w * h * nChannels];
        this.fpixels = new float[w * h * nChannels];
        this.w = w;
        this.h = h;

    }
    Bitmap_R32G32B32(Bitmap_RGB8 bitr8g8b8){
        super();
        this.w =            bitr8g8b8.w;
        this.h =            bitr8g8b8.h;
        this.nChannels = 4;
        this.fpixels = new float[w * h * 4];
        for (int y = 0; y < bitr8g8b8.h; y++) {
            for (int x = 0; x < bitr8g8b8.w; x++) {
                ColorBase cB =  bitr8g8b8.getPixel(x, y);
                int ptr = (w*y*4)+(4*x);
                this.fpixels[ptr+00]=cB.c0;
                this.fpixels[ptr+1]=cB.c1;
                this.fpixels[ptr+2]=cB.c2;
                this.fpixels[ptr+3]=1.f;   
            }
        }

        



    }

     int Mod(int a, int b) {
         int n = (int)(a/b);
         a -= n*b;
         if (a < 0) a += b;
         return a;
     }



     /*
     
     */
    ColorBase  getTexel(int x, int y, WRAP_MODE mode){
        float fwidth =  (float)this.w;
        float fheight =  (float)this.h;
        float fx = (float)  Math.floor((x)); 
        float fy = (float)  Math.floor((y)); 
        if(mode == WRAP_MODE.BLACK){
            if(fx > fwidth ||fx<0 ||fy > fheight ||fy< 0){
              return new ColorBase(0,0,0) ;
            }
        }else if(mode == WRAP_MODE.REPEAT){
            fx =  (float)Mod((int)fx, this.w);
             fy = (float)Mod((int)fy, this.h);
        
        }else if(mode == WRAP_MODE.REPEAT){
            fx =  (float)Mod((int)fx, this.w);
             fy = (float)Mod((int)fy, this.h);
        }

        int ifx = (int)fx;
        int ify = (int)fy;
         return getPixel(ifx, ify);
    }

    ColorBase getTexelBilinearInterpolate(float u, float v, WRAP_MODE mode ){
        float fwidth =  (float)this.w;
        float fheight =  (float)this.h;
        int ix = (int)  Math.floor((u * fwidth)); 
        int  iy = (int)  Math.floor((v * fheight)); 
        ColorBase c00 = getTexel( ix, iy, mode);
        ColorBase c10 = getTexel( ix+1, iy, mode);
        ColorBase c01 =  getTexel( ix, iy+1, mode);
        ColorBase c11 = getTexel( ix+1, iy+1, mode);
        ColorBase c0 = Lerp(1, c00, c01);
        ColorBase c1  = Lerp(1, c10, c11);

         
         
        



       return new ColorBase(); 
    }

    void forEach2Bitmaps2D(ForEach2Bitmaps2DFun_IntIntColorColorVoid<Integer> op){
        for (int y = 0; y < this.h; y++) {
            for (int x = 0; x < this.w; x++) {
                int iptr = this.w *y*this.nChannels + x*this.nChannels;
                ColorBase base = new ColorBase(this.fpixels[iptr + 0], this.fpixels[iptr + 1], this.fpixels[iptr + 2]);
                op.apply(x, y);
            }
        }
    }
    void fillAll(ColorBase basergb) {
        int npixels = this.h * this.w;
        for (int i = 0; i < npixels; i++) {
            int iptr = i * 4;
            
            this.fpixels[iptr + 0] = basergb.c0;
            this.fpixels[iptr + 1] = basergb.c1;
            this.fpixels[iptr + 2] = basergb.c2;
        }
    }

  
    void fillAll(Fill_1FunctionColorBase<Integer, ColorBase > fFill, Bitmap_R32G32B32 newbitmap) {

        int npixels = this.h * this.w;
        for (int i = 0; i < npixels; i++) {
            int iptr = i * 4;
            ColorBase base = new ColorBase(this.fpixels[iptr + 0], this.fpixels[iptr + 1], this.fpixels[iptr + 2]);
            ColorBase res = fFill.apply(i,base);
            newbitmap.fpixels[iptr + 0] = res.c0;
            newbitmap.fpixels[iptr + 1] = res.c1;
            newbitmap.fpixels[iptr + 2] = res.c2;

        }
    }
    void fillAll(Fill_1FunctionColorBase<Integer, ColorBase > fFill) {

        int npixels = this.h * this.w;
        for (int i = 0; i < npixels; i++) {
            int iptr = i * 4;
            ColorBase base = new ColorBase(this.fpixels[iptr + 0], this.fpixels[iptr + 1], this.fpixels[iptr + 2]);
            ColorBase res = fFill.apply(i,base);
            this.fpixels[iptr + 0] = res.c0;
            this.fpixels[iptr + 1] = res.c1;
            this.fpixels[iptr + 2] = res.c2;
            

        }
    }
    void fillAll(Fill_1FunctionColorBaseVoid<Integer, ColorBase > fFill) {

        int npixels = this.h * this.w;
        for (int i = 0; i < npixels; i++) {
            int iptr = i * 4;
            ColorBase base = new ColorBase(this.fpixels[iptr + 0], this.fpixels[iptr + 1], this.fpixels[iptr + 2]);
            fFill.apply(i,base);
            

        }
    }


    void fillAll(Fill_1Function<Integer,  Float> fFill) {

        int npixels = this.h * this.w;
        for (int i = 0; i < npixels; i++) {
            int iptr = i * 4;
            this.fpixels[iptr + 0] = fFill.apply(i);
            this.fpixels[iptr + 1] = fFill.apply(i);
            this.fpixels[iptr + 2] = fFill.apply(i);

        }
    }
    
    
    void fillAll2d(Fill_2Function<Integer, Integer, Float> fFill) {

        for (int y = 0; y < this.h; y++) {
            for (int x = 0; x < this.w; x++) {
                fFill.apply(x, y);
            }
        }
    }

    void fillAll2dCColorBase(Fill_2DFunctionColorRGB<Integer, Integer, ColorBase, Float> fFill) {

        for (int y = 0; y < this.h; y++) {
            for (int x = 0; x < this.w; x++) {
                int iptr = this.w * y + x;
                ColorBase base = new ColorBase(this.fpixels[iptr + 0], this.fpixels[iptr + 1], this.fpixels[iptr + 2]);
                ColorBase resultColor = fFill.apply(x, y, base);
                this.fpixels[iptr + 0] = resultColor.c0;
                
                this.fpixels[iptr + 1] = resultColor.c1;
                this.fpixels[iptr + 2] = resultColor.c2;
                ;

            }
        }
    }
    void forEach2D(Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase> op){
        for (int y = 0; y < this.h; y++) {
            for (int x = 0; x < this.w; x++) {
                int iptr = this.w *y*this.nChannels + x*this.nChannels;
                ColorBase base = new ColorBase(this.fpixels[iptr + 0], this.fpixels[iptr + 1], this.fpixels[iptr + 2]);
                ColorBase rcolor = op.apply(x, y, base);
                this.fpixels[iptr + 0] =  rcolor.c0;
                
                this.fpixels[iptr + 1] =  rcolor.c1;
                this.fpixels[iptr + 2] =  rcolor.c2;
                ;

            }
        }
    }
    void mult2D(float f){
        Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
            ColorBase b = new ColorBase();
            b.c0= colorBase.c0*f;
            b.c1=colorBase.c1*f;
            b.c2=colorBase.c2*f;
            b.c0 = Clamp(b.c0, 0.f, 1.f);
            b.c1 = Clamp(b.c1, 0.f, 1.f);
            b.c2 = Clamp(b.c2, 0.f, 1.f);


            return b;
        };
        forEach2D(op);
    }

   
    void div2D(float f){
        Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
            ColorBase b = new ColorBase();
            b.c0= colorBase.c0/f;
            b.c1=colorBase.c1/f;
            b.c2=colorBase.c2/f;
            return b;
        };
        this.forEach2D(op);
    }
    void add2D(float f){
        Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
            ColorBase b = new ColorBase();
            b.c0= colorBase.c0+f;
            b.c1=colorBase.c1+f;
            b.c2=colorBase.c2+f;
            
            
            
            return b;
        };
        this.forEach2D(op);
    }
    void add2D(final Bitmap_R32G32B32 bitmap){
        Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
            ColorBase base = bitmap.getPixel(x, y);
            ColorBase b = new ColorBase(0,0,0);
            b.c0= colorBase.c0+base.c0;
            b.c1=colorBase.c1+base.c1;
            b.c2=colorBase.c2+base.c2;
            b.c0 = Clamp(b.c0, 0.f, 1.f);
            b.c1 = Clamp(b.c1, 0.f, 1.f);
            b.c2 = Clamp(b.c2, 0.f, 1.f);
            
            
            return b;
        };
        forEach2D(op);
    }
    void sub2D(float f){
        Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
            ColorBase b = new ColorBase();
            b.c0= colorBase.c0-f;
            b.c1=colorBase.c1-f;
            b.c2=colorBase.c2-f;
            b.c0 = Clamp(b.c0, 0.f, 1.f);
            b.c1 = Clamp(b.c1, 0.f, 1.f);
            b.c2 = Clamp(b.c2, 0.f, 1.f);
            return b;
        };
        forEach2D(op);
    }
    

    static  Bitmap_R32G32B32 multByComponent(Bitmap_R32G32B32 a, Bitmap_R32G32B32  b){
        assert(a.w==b.w);
        assert(a.h==b.h);
        Fill_1Function<Integer, ColorBase> op = (i)->{
            int nipixel = i*4;
            float c0 = a.fpixels[nipixel+0] * b.fpixels[nipixel+0];
            float c1 = a.fpixels[nipixel+1] * b.fpixels[nipixel+1];
            float c2 = a.fpixels[nipixel+2] * b.fpixels[nipixel+2];
            return new ColorBase(c0, c1, c2);
        };
        a.foreachAll(op);


        return a;
    }
    
            
static  Bitmap_R32G32B32 changeLuminance(Bitmap_R32G32B32 src, Bitmap_R32G32B32 Lold, Bitmap_R32G32B32  Lnew){
        assert(Lnew.w==Lold.w);
        assert(Lnew.h==Lold.h);
        Bitmap_R32G32B32 newBitmap = src.cloneBitmap();
            Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
                ColorBase b = new ColorBase();
                ColorBase LnewColorBase =  Lnew.getPixel(x, y);
                ColorBase LoldColorBase =  Lold.getPixel(x, y);
                ColorBase colorSrc =  src.getPixel(x, y);
                colorBase  =  ColorBase.ChangeLum(colorSrc, LnewColorBase.c0, LoldColorBase.c0);
                newBitmap.setPixel(x, y, colorBase);
                return b;
            };
        newBitmap.forEach2D(op);
        return newBitmap;

    }
    static  Bitmap_R32G32B32 divByComponent(Bitmap_R32G32B32 a, Bitmap_R32G32B32  b){
        assert(a.w==b.w);
        assert(a.h==b.h);
        Fill_1Function<Integer, ColorBase> op = (i)->{
            int nipixel = i*4;
            float c0 = a.fpixels[nipixel+0] / b.fpixels[nipixel+0];
            float c1 = a.fpixels[nipixel+1] / b.fpixels[nipixel+1];
            float c2 = a.fpixels[nipixel+2] / b.fpixels[nipixel+2];
            return new ColorBase(c0, c1, c2);
        };
        a.foreachAll(op);


        return a;
    }
    static  Bitmap_R32G32B32 addByComponent(Bitmap_R32G32B32 a, Bitmap_R32G32B32  b){
        assert(a.w==b.w);
        assert(a.h==b.h);
        Fill_1Function<Integer, ColorBase> op = (i)->{
            int nipixel = i*4;
            float c0 = a.fpixels[nipixel+0] + b.fpixels[nipixel+0];
            float c1 = a.fpixels[nipixel+1] + b.fpixels[nipixel+1];
            float c2 = a.fpixels[nipixel+2] + b.fpixels[nipixel+2];
            return new ColorBase(c0, c1, c2);
        };
        a.foreachAll(op);


        return a;
    }
    static  Bitmap_R32G32B32 subsByComponent(Bitmap_R32G32B32 a, Bitmap_R32G32B32  b){
        assert(a.w==b.w);
        assert(a.h==b.h);
        Fill_1Function<Integer, ColorBase> op = (i)->{
            int nipixel = i*4;
            float c0 = a.fpixels[nipixel+0] - b.fpixels[nipixel+0];
            float c1 = a.fpixels[nipixel+1] - b.fpixels[nipixel+1];
            float c2 = a.fpixels[nipixel+2] - b.fpixels[nipixel+2];
            return new ColorBase(c0, c1, c2);
        };
        a.foreachAll(op);


        return a;
    }





    float Lerp(float t , float a, float b){
        return a+ (b-a)*t;
    }
    ColorBase  Lerp(float t , ColorBase a, ColorBase b){
        ColorBase  cres = new  ColorBase();
        cres.c0 = Lerp(t, a.c0, b.c0);
        cres.c1 = Lerp(t, a.c1, b.c1);
        cres.c2 = Lerp(t, a.c2, b.c2);
        return cres;
    }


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
        
        Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
            ColorBase b = new ColorBase();
            b.c0 = Clamp(colorBase.c0, low, high);
            b.c1 = Clamp(colorBase.c1, low, high);
            b.c2 = Clamp(colorBase.c2, low, high);
            return b;
        };
        forEach2D(op);
    }

    ColorBase Max(){
        ColorBase[] cMax = new ColorBase[1];
        cMax[0] = ColorBase.colorBaseMIN_FLT;
        
        Fill_1FunctionColorBaseVoid<Integer, ColorBase> op = (i, base)->{
            cMax[0] = ColorBase.Max(base, cMax[0]);

        };
        
        
        this.fillAll(op);
         return cMax[0];

        
    }
    ColorBase Min(){
        ColorBase[] cMin = new ColorBase[1];
        cMin[0] = ColorBase.colorBaseMAX_FLT;
        
        Fill_1FunctionColorBaseVoid<Integer, ColorBase> op = (i, base)->{
            cMin[0] = ColorBase.Min(base, cMin[0]);

        };
        
        
        this.fillAll(op);
         return cMin[0];

        
    }
    float Log2Lmax(){
        return this.Log2Lmax(1e-9f);
    }
    float Log2Lmax( float delta){
        return TMO.log2((float)(this.Lmax+delta));
    }
    float Log2Lmin(){
        return this.Log2Lmin(1e-9f);
    }
    float Log2Lmin( float delta){
        return TMO.log2((float)(this.Lmin+delta));
    }



    void mult2D(ColorBase c){
        Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
            ColorBase b = new ColorBase();
            b.c0= colorBase.c0*c.c0;
            b.c1=colorBase.c1*c.c1;
            b.c2=colorBase.c2*c.c2;
            b.c0 = Clamp(b.c0, 0.f, 1.f);
            b.c1 = Clamp(b.c1, 0.f, 1.f);
            b.c2 = Clamp(b.c2, 0.f, 1.f);
            return b;
        };
        forEach2D(op);
    }

    
    void div2D(ColorBase c){
        Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
            ColorBase b = new ColorBase();
            b.c0= colorBase.c0/c.c0;
            b.c1=colorBase.c1/c.c1;
            b.c2=colorBase.c2/c.c2;
            b.c0 = Clamp(b.c0, 0.f, 1.f);
            b.c1 = Clamp(b.c1, 0.f, 1.f);
            b.c2 = Clamp(b.c2, 0.f, 1.f);
            return b;
        };
        forEach2D(op);
    }




    void add2D(ColorBase c){
        Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
            ColorBase b = new ColorBase();
            b.c0= colorBase.c0+c.c0;
            b.c1=colorBase.c1+c.c1;
            b.c2=colorBase.c2+c.c2;
            b.c0 = Clamp(b.c0, 0.f, 1.f);
            b.c1 = Clamp(b.c1, 0.f, 1.f);
            b.c2 = Clamp(b.c2, 0.f, 1.f);
            return b;
        };
        forEach2D(op);
    }
    
    void sub2D(ColorBase c){
        Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
            ColorBase b = new ColorBase();
            b.c0= colorBase.c0-c.c0;
            b.c1=colorBase.c1-c.c1;
            b.c2=colorBase.c2-c.c2;
            b.c0 = Clamp(b.c0, 0.f, 1.f);
            b.c1 = Clamp(b.c1, 0.f, 1.f);
            b.c2 = Clamp(b.c2, 0.f, 1.f);
            return b;
        };
        forEach2D(op);
    }
    

    Bitmap_R32G32B32 cloneBitmap(){
        Bitmap_R32G32B32  bitmap = new Bitmap_R32G32B32(this.w, this.h);
        return bitmap;
    }
    Bitmap_R32G32B32 deepCpyBitmap(){
        Bitmap_R32G32B32  bitmap = new Bitmap_R32G32B32(this.w, this.h);
        System.arraycopy(this.fpixels, 0, bitmap.fpixels, 0, this.fpixels.length);
        bitmap.lightnessType = this.lightnessType;
        bitmap.Lmax = this.Lmax;
        bitmap.Lmin = this.Lmin;
        return bitmap;
    }

    Bitmap_R32G32B32  forEach2DCoords( GeoOperation_2DFunctionV2i<Integer,Integer,Vector2i> op, Bitmap_R32G32B32 newbitmap){
         
        newbitmap.fillAll(new ColorBase(0,0,0));
        for (int y = 0; y < this.h; y++) {
            for (int x = 0; x < this.w; x++) {
                    Vector2i icoord= op.apply(x, y);
                    if(null==icoord)continue;
                    if(icoord.x==-1|| icoord.y == -1){
                        continue;    
                    };
                    ColorBase c =  this.getPixel(icoord.x, icoord.y);
                    newbitmap.setPixel(x, y, c);

                    

            }
        }
        return newbitmap;
    }
    Bitmap_R32G32B32  forEach2DCoords( GeoOperation_2DFunctionV2i<Integer,Integer,Vector2i> op){
        Bitmap_R32G32B32 newbitmap = cloneBitmap();
        newbitmap.fillAll(new ColorBase(0,0,0));
        for (int y = 0; y < this.h; y++) {
            for (int x = 0; x < this.w; x++) {
                    Vector2i icoord= op.apply(x, y);
                    ColorBase c =  this.getPixel(icoord.x, icoord.y);
                    newbitmap.setPixel(x, y, c);

                    

            }
        }
        return newbitmap;
    }
    Bitmap_R32G32B32 translate( int transformx, int transformy ){
        GeoOperation_2DFunctionV2i<Integer,Integer,Vector2i> op = (x, y)->{
            Vector2i v=new Vector2i(x+transformx , y+transformy);
            return v;
        };
       return forEach2DCoords(op);
    }
    Bitmap_R32G32B32 translate( int transformx, int transformy , WRAP_MODE wrap, ORIGIN_COORDS origin){
        GeoOperation_2DFunctionV2i<Integer,Integer,Vector2i> op = (x, y)->{
            Vector2i v=new Vector2i(x+transformx , y+transformy);
            return v;
        };
       return forEach2DCoords(op);
    }
    Bitmap_R32G32B32 crop(final  int xx, final int yy ,final int width,final int height , ColorBase newbkg, ORIGIN_COORDS origin){
        Bitmap_R32G32B32 newbitmap = new Bitmap_R32G32B32(this.w, this.h);
        
        newbitmap.fillAll(newbkg);
        GeoOperation_2DFunctionV2i<Integer,Integer,Vector2i> op = (xold, yold)->{
            Vector2i v=new Vector2i();
            
            if( xold  < xx || xold > xx+width ){
                v.x = -1;
            }
            else {
                v.x = xold;
            }
            if(yold  < yy|| yold > yy+height ){
                v.y = -1;
            }else  {
                v.y = yold;
            }
            
            return v;
            
            
        }; 
       return forEach2DCoords(op, newbitmap);
    }
    void print(){
        System.out.println(" ");System.out.println(" ");
        int h = this.h;
        int w = this.w;
        for(int y = 0; y<h; y++ ){
            for(int x = 0; x<w; x++ ){
                
                System.out.printf("%.3f",this.getPixel(x, y).c0);
                System.out.print(" ");
            }
            System.out.println(" ");
        }
    }
    void print(int w, int h){
        System.out.println(" ");System.out.println(" ");
        
        for(int y = 0; y<h; y++ ){
            for(int x = 0; x<w; x++ ){
                
                System.out.printf("%.3f ",this.getPixel(x, y).c0, this.getPixel(x, y).c1,this.getPixel(x, y).c2);
                System.out.print(" ");
            }
            System.out.println(" ");
        }
    }


    static double noiseSin(double x, double y, double n){
        double paramx=12.9898; 
        double paramy=78.233;
         double paramz=43758.5453;
         
        x = x+n;
        y = y+n;
        double dots = (x*paramx+y*paramy)*paramz;
        dots =  Math.sin(dots);
       double frac = dots-Math.floor(dots);
        return frac;
    }
    
    // n :  phase

    static double  Step1(double u, double v ,double n){
            double b = 2.0;
            double  c = -12.0;

            return (1.0 / (4.0 + b * 4.0 + Math.abs(c))) * (
                noiseSin(u-1.0,v-1.0 , n) +
                noiseSin(u+0.0,v+-1.0, n) * b +
                noiseSin(u+.0,v+ -1.0 , n) +
                noiseSin(u+-1.0,v+ 0.0 ,n) * b +
                noiseSin(u+0.0,v+ 0.0 , n) * c +
                noiseSin(u+1.0,v+ 0.0 , n) * b +
                noiseSin(u+-1.0,v+ 1.0, n) +
                noiseSin(u+0.0,v +1.0 , n) * b +
                noiseSin(u+1.0,v+ 1.0 , n)
            );
        }
        static double Step2(double u, double v ,double n){{
            double b = 2.0;
            double c = 4.0;
            return (1.0 / (4.0 + b * 4.0 + Math.abs(c))) * (
                Step1(u-1.0,v-1.0 , n) +
                Step1(u+0.0,v+-1.0, n) * b +
                Step1(u+.0,v+ -1.0 , n) +
                Step1(u+-1.0,v+ 0.0 ,n) * b +
                Step1(u+0.0,v+ 0.0 , n) * c +
                Step1(u+1.0,v+ 0.0 , n) * b +
                Step1(u+-1.0,v+ 1.0, n) +
                Step1(u+0.0,v +1.0 , n) * b +
                Step1(u+1.0,v+ 1.0 , n)
            );
        }
        }
        static double  Step3Gray(double u, double v, double n){
             return Step1(u, v, n);

        }


        /*
        http://www.ozone3d.net/blogs/lab/20110427/glsl-random-generator/
https://www.shadertoy.com/view/4sSXDW
 http://devlog-martinsh.blogspot.fr/2013/05/image-imperfections-and-film-grain-post.html
 http://gregory-igehy.hatenadiary.com/entry/2015/12/11/005038
        */
     Bitmap_R32G32B32 pnoise_texture(){

        
        Bitmap_R32G32B32 bitmapR32G32B32Out= new Bitmap_R32G32B32(this.w, this.h);
        
        ForEach2Bitmaps2DFun_IntIntColorColorVoid<Integer> op = (i,j)->{
            
           double u = ((double)i+.5) / this.w;
           double v =((double)(j)+.5) / this.h;
        //    u = u * 2 -1.0;
        //    v = v * 2 -1.0;
            double doffset =  Step3Gray(u, v, .5);
            float f = (float)doffset;
            f=f+.5f;
            bitmapR32G32B32Out.setPixel(i, j, new ColorBase(f,f,f));

        };
         

        this.forEach2Bitmaps2D(op);
        bitmapR32G32B32Out.print();
        return  bitmapR32G32B32Out;

     }





    /*
        (-1, +1);
        t=3
    */

    float KernelLanczosSinc1d(float x, float tau){
        x =Math.abs(x);
        if (x < 1e-5) return 1.f;
        if (x > 1.)   return 0.f;
        x *= Math.PI;
        float sinc = (float)Math.sin(x * tau) / (x * tau);
        float lanczos = (float)Math.sin(x) / x;
        return sinc * lanczos;

    }
    float KernelGauss(float x, float y, float sigma){
        
        float norm = 1.f/(2.f*(float)Math.PI*sigma*sigma);
        
        float dx = x - 0;
        float dy = y - 0;


        float dif = (dx*dx+dy*dy)/(2.f*sigma*sigma);
        float g = norm*(float)Math.exp((float)-dif);
        return g;

    }
    // https://es.mathworks.com/matlabcentral/fileexchange/58736-regularized-least-square-tikhonov-regularization-test-for-hilbert-matrix
    Bitmap_R32G32B32 gaussianSlowfilter(float sigma){
        
        // float g0 = KernelGauss(1, 1,  .6f);
        // float g1 = KernelGauss(-1, -1,  .6f);
        
        // float g2 = KernelGauss(1, 1,  1.6f);
        // float g3 = KernelGauss(-1, -1,  1.6f);
        



// //         cuidado la matrix del kernel debe ser impar 3, 5, 7...blaba


//         int  pixelRadX=3;
//         int  pixelRadY=3;
//         int  pixelWidth=pixelRadX*2+1;
//         int  pixelHeight=pixelRadY*2+1;
//         float cntN = 0.f;
//         float [] fKernel = new float[pixelHeight*pixelWidth];
//         for(int  y = -pixelRadY; y<=pixelRadY; y++  ){
//             for(int  x = -pixelRadX; x<=pixelRadX; x++  ){
                
//                 float fx = (float)x/pixelRadX;
//                 float fy =(float)y/pixelRadY;
//                  // KernelGauss(fx, fy,  sigma);
//                 int offsetY = (y+pixelRadY)*(pixelWidth);
//                  int offset = (x+pixelRadX);
//                  offset = offset + offsetY;
//                  fKernel[offset]=KernelGauss(fx, fy, sigma);
//                  cntN+= KernelGauss(fx, fy, sigma);
//              //     System.out.print(" "+x+" "+y+ " "+KernelGauss(fx, fy, sigma));
//             }

//             // System.out.println(" ");
//         }


     


         int  filterRad=6;
         
         int  filterWidth=filterRad*2+1;

         float   ffilterRad = (float)filterRad;;
         float   ffilterWidth=(float)(filterRad*2+1);
         


         Bitmap_R32G32B32 bitmapR32G32B32Out= new Bitmap_R32G32B32(32, 32);
         bitmapR32G32B32Out.fillAll(new ColorBase(01,1,1));




        float [] fKernel = new float[filterWidth];
        float weight = 0.f;
        for (int i = 0; i <filterWidth; i++){
            float dif =  ((float)i - ffilterRad)/ffilterWidth; 
            float e =  -(dif*dif)/2.f;
            float r = (float )Math.exp(e);
            weight +=r;
            fKernel[i]=r;
        }
        float invK = 1.f/weight;
        for (int i = 0; i <filterWidth; i++){
            fKernel[i]*=invK;;

        }



        // Bitmap_R32G32B32 bitmapR32G32B32Out= this.convolve(fKernel, pixelWidth , pixelHeight);
        
        //return bitmapR32G32B32Out;
         bitmapR32G32B32Out = bitmapR32G32B32Out.convolve1d(fKernel, filterWidth, filterWidth, true);
         bitmapR32G32B32Out.print();
        bitmapR32G32B32Out = bitmapR32G32B32Out.convolve1d(fKernel, filterWidth, filterWidth, false);
         bitmapR32G32B32Out.print();

        return bitmapR32G32B32Out;
    }
    Bitmap_R32G32B32 medianfilter(){
        

        
        float filter[][]={
            {1.f/9.f,1.f/9.f, 1.f/9.f,},
            {1.f/9.f,1.f/9.f, 1.f/9.f,},
            {1.f/9.f,1.f/9.f, 1.f/9.f,},
            
        };
            int filterWidth = 3;
            int filterHeight =3;
            

        Bitmap_R32G32B32 bitmapR32G32B32Out = this.convolve(filter, filterWidth , filterHeight);


        return bitmapR32G32B32Out;

    }
//     https://github.com/abadams/ImageStack/blob/24cd9843c83c27a566a71a1c933992c89159957c/src/Calculus.cpp
    
    Bitmap_R32G32B32 lanczosfilter(int filterWidth, float tau){
        Bitmap_R32G32B32  filter = new Bitmap_R32G32B32(filterWidth, filterWidth);
        float  ffilterRadx =    filter.w/2;
        float ffilterRady =    filter.h/2;
        float ffilterWidth = (float )filter.w;
        float ffilterHeight = (float )filter.h;
        float weight =0 ;
        for(int j = 0; j < filter.h; j++){
            for(int i = 0; i < filter.w; i++){
                float difX =  ((float)i - ffilterRadx)/ffilterWidth; 
                float difY =  ((float)j - ffilterRady)/ffilterHeight;
                float r = KernelLanczosSinc1d(difX ,  tau)*KernelLanczosSinc1d(difY,tau);  
                weight +=r;
                filter.setPixel(i, j, new ColorBase(r,r,r));
            }
        }
        // filter.mult2D(weight);        
         filter.print();
        Bitmap_R32G32B32 bitmapR32G32B32Out = this.convolve(filter);
        
        return bitmapR32G32B32Out;

    }
    Bitmap_R32G32B32 gaussfilter(int filterWidth, float sigma){
        
        Bitmap_R32G32B32  filter = new Bitmap_R32G32B32(filterWidth, filterWidth);
        float  ffilterRadx =    filter.w/2;
        float ffilterRady =    filter.h/2;
        float ffilterWidth = (float )filter.w;
        float ffilterHeight = (float )filter.h;
        float weight =0 ;
        for(int j = 0; j < filter.h; j++){
            for(int i = 0; i < filter.w; i++){
                float difX =  ((float)i - ffilterRadx)/ffilterWidth; 
                float difY =  ((float)j - ffilterRady)/ffilterHeight;
                float e =  -(difX*difX+difY*difY)/2.f; 
                float r = (float )Math.exp(e);
                
                r  = KernelGauss(i-ffilterRadx,j-ffilterRady,sigma);
                weight +=r;
                filter.setPixel(i, j, new ColorBase(r,r,r));
            }
        }
        filter.mult2D(weight);        
filter.print();

         Bitmap_R32G32B32 bitmapR32G32B32Out = this.convolve(filter);



        return bitmapR32G32B32Out;

    }
    Bitmap_R32G32B32 convolve1d(float filter[], int filterWidth, int filterHeight, boolean hor){
        Bitmap_R32G32B32 newbitmap = new Bitmap_R32G32B32(this.w, this.h);
        newbitmap.fillAll(new ColorBase(0,0,0) );
        int oldh = newbitmap.h;
        int oldw = newbitmap.w;
        int newh =  newbitmap.h - filterHeight +1;
        int neww = newbitmap.w- filterWidth +1;

        int filterRadX  =  filterWidth /2 + 1;
        int filterRadY  =  filterHeight /2 + 1;
        int i = 0;
        int j = 0;
        
        if(hor){

       
            for( i  = 0; i< oldh ; i++){
                for(j=0; j < oldw; j++){
                    
                    

                    ColorBase c=new ColorBase();
                    // for(int y = i; y< i+filterHeight ; y++){
                        for(int x = j ; x < j+ filterWidth; x++){
                            
                        int filtercoordx = x-j;
                        // int filtercoordy = y-i;
                        // int offset = filterWidth*filtercoordy + filtercoordx ;
                        int offset =  filtercoordx ;
                            float fx =  filter[offset];
                        int cx = x-filterWidth/2;
                        // int cy = y-filterHeight/2;
                        ColorBase cgx;
                            if(hor){
                                cgx =   this.getPixel(cx, i);
                            }else{
                                cgx =   this.getPixel(i,cx);
                            }
                            
                            cgx = ColorBase.multbyscalar(cgx,fx);
                    //         float ff = cgx.c0;
                            c = ColorBase.add(c, cgx);
                            
                            
                        }
            
                    //}
                    
                
                    newbitmap.setPixel(j, i, c);

                    // if(i==7){
                    //     System.out.println("");
                    //     for(int xx=0; xx<oldw;xx++){
                    //         System.out.print(" "+newbitmap.getPixel(xx, i).c0);
                            
                    //     }
                        
                    // }
                }

            }
    }
        if(!hor){ // vertical

       
            for( i  = 0; i< oldh ; i++){
                for(j=0; j < oldw; j++){
                    
                    

                    ColorBase c=new ColorBase();
                    // for(int y = i; y< i+filterHeight ; y++){
                        for(int x = i ; x < i+ filterWidth; x++){
                            
                        int filtercoordx = x-i;
                        // int filtercoordy = y-i;
                        // int offset = filterWidth*filtercoordy + filtercoordx ;
                        int offset =  filtercoordx ;
                            float fx =  filter[offset];
                        int cx = x-filterWidth/2;
                        // int cy = y-filterHeight/2;
                        ColorBase cgx;
                        cgx =   this.getPixel(i,cx);
                            
                            cgx = ColorBase.multbyscalar(cgx,fx);
                    //         float ff = cgx.c0;
                            c = ColorBase.add(c, cgx);
                            
                            
                        }
            
                    //}
                    
                
                    newbitmap.setPixel(j, i, c);

                    // if(i==7){
                    //     System.out.println("");
                    //     for(int xx=0; xx<oldw;xx++){
                    //         System.out.print(" "+newbitmap.getPixel(xx, i).c0);
                            
                    //     }
                        
                    // }
                }

            }
    }


        return newbitmap;
        
    }
    Bitmap_R32G32B32 convolve(Bitmap_R32G32B32 filter){
        Bitmap_R32G32B32 newbitmap = new Bitmap_R32G32B32(this.w, this.h);
        assert(filter.h==filter.w);
        newbitmap.fillAll(new ColorBase(0,0,0) );
        int oldh = newbitmap.h;
        int oldw = newbitmap.w;
        int newh =  newbitmap.h - filter.h +1;
        int neww = newbitmap.w- filter.w +1;

        int filterRadX  =  filter.w /2 + 1;
        int filterRadY  =  filter.h /2 + 1;
        int i = 0;
        int j = 0;
        int filterHeight=filter.h;
        int filterWidth=filter.w;

        
        for( i  = 0; i< oldh ; i++){
            for(j=0; j < oldw; j++){
                
                
                if(i==16 && j==16){
                    // System.out.print("b");
                }

                ColorBase c=new ColorBase();
                for(int y = i; y< i+filterHeight ; y++){
                    for(int x = j ; x < j+ filterWidth; x++){
                        
                       int filtercoordx = x-j;
                       int filtercoordy = y-i;
                        // float fx =  filter[filtercoordy][filtercoordx];;
                       float  fx = filter.getPixel(filtercoordx, filtercoordy).c0;
                       int cx = x-filterWidth/2;
                       int cy = y-filterHeight/2;
                        ColorBase cgx =   this.getPixel(cx, cy);
                        cgx = ColorBase.multbyscalar(cgx,fx);
                //         float ff = cgx.c0;
                        c = ColorBase.add(c, cgx);
                        
                        
                    }
        
                }
                
               
                newbitmap.setPixel(j, i, c);

                // if(i==7){
                //     System.out.println("");
                //     for(int xx=0; xx<oldw;xx++){
                //         System.out.print(" "+newbitmap.getPixel(xx, i).c0);
                        
                //     }
                    
                // }
            }

        }
        return newbitmap;

    }
    Bitmap_R32G32B32 convolve(float filter[][], int filterWidth, int filterHeight){
        Bitmap_R32G32B32 newbitmap = new Bitmap_R32G32B32(this.w, this.h);
        newbitmap.fillAll(new ColorBase(0,0,0) );
        
        int oldh = newbitmap.h;
        int oldw = newbitmap.w;
        int newh =  newbitmap.h - filterHeight +1;
        int neww = newbitmap.w- filterWidth +1;

        int filterRadX  =  filterWidth /2 + 1;
        int filterRadY  =  filterHeight /2 + 1;
        int i = 0;
        int j = 0;
        
        
        for( i  = 0; i< oldh ; i++){
            for(j=0; j < oldw; j++){
                
                

                ColorBase c=new ColorBase();
                for(int y = i; y< i+filterHeight ; y++){
                    for(int x = j ; x < j+ filterWidth; x++){
                        
                       int filtercoordx = x-j;
                       int filtercoordy = y-i;
                        float fx =  filter[filtercoordy][filtercoordx];;
                       int cx = x-filterWidth/2;
                       int cy = y-filterHeight/2;
                        ColorBase cgx =   this.getPixel(cx, cy);
                        cgx = ColorBase.multbyscalar(cgx,fx);
                //         float ff = cgx.c0;
                        c = ColorBase.add(c, cgx);
                        
                        
                    }
        
                }
                
               
                newbitmap.setPixel(j, i, c);

                // if(i==7){
                //     System.out.println("");
                //     for(int xx=0; xx<oldw;xx++){
                //         System.out.print(" "+newbitmap.getPixel(xx, i).c0);
                        
                //     }
                    
                // }
            }

        }
        




        return newbitmap;
    }
    Bitmap_R32G32B32 flip(boolean horizontalFlip,boolean  verticalFlip, ColorBase newbkg){
        Bitmap_R32G32B32 newbitmap = new Bitmap_R32G32B32(this.w, this.h);
        newbitmap.fillAll(newbkg);
        
        GeoOperation_2DFunctionV2i<Integer,Integer,Vector2i> op = (xold, yold)->{
            Vector2i v=new Vector2i();

        
            if(horizontalFlip){
                v.x =(int)Math.floor(Clamp(this.w-xold, 0, this.w));
            }else {
                v.x = xold;
            }
            if(verticalFlip){
                v.y =(int)Math.floor(Clamp(this.h-yold, 0, this.h));
            }else {
                v.y = yold;
            }
            
            
            
            
            
             
             
            return v;
            
            
        }; 
        return forEach2DCoords(op, newbitmap);

    }

    Bitmap_R32G32B32 rotate(int xorigin, int yorigin, float rotDegree, ColorBase newbkg){
        Bitmap_R32G32B32 newbitmap = new Bitmap_R32G32B32(this.w, this.h);
        newbitmap.fillAll(newbkg);
        float c = (float )Math.cos(Math.toRadians(rotDegree));
        float s = (float )Math.sin(Math.toRadians(rotDegree));
        GeoOperation_2DFunctionV2i<Integer,Integer,Vector2i> op = (xold, yold)->{
            Vector2i v=new Vector2i();
            // translate
            xold =  xold-xorigin;
            yold =  yold-yorigin;

            float fx =  (float)xold*c - (float)yold*s;
            float fy = (float)xold*s + (float)yold*c;

            //clamp and inverse tranlation
            fx = Clamp(fx+(float)xorigin, 0, this.w);
            fy=Clamp(fy+(float)yorigin, 0, this.h);
             v.x = (int )Math.floor(fx);
             v.y = (int )Math.floor(fy);
             
             
            return v;
            
            
        }; 
        return forEach2DCoords(op, newbitmap);

    }
    Bitmap_R32G32B32 rotate(float rotDegree, ColorBase newbkg){
        Bitmap_R32G32B32 newbitmap = new Bitmap_R32G32B32(this.w, this.h);
        newbitmap.fillAll(newbkg);
        float c = (float )Math.cos(Math.toRadians(rotDegree));
        float s = (float )Math.sin(Math.toRadians(rotDegree));
        

        GeoOperation_2DFunctionV2i<Integer,Integer,Vector2i> op = (xold, yold)->{
            Vector2i v=new Vector2i();
            float fx =  (float)xold*c - (float)yold*s;
            float fy = (float)xold*s + (float)yold*c;
            fx = Clamp(fx, 0, this.w);
            fy=Clamp(fy, 0, this.h);
             v.x = (int )Math.floor(fx);
             v.y = (int )Math.floor(fy);
             
             
            return v;
            
            
        }; 
        return forEach2DCoords(op, newbitmap);
    }

     Bitmap_R32G32B32 channel(int solot){
            return cloneBitmap();
     }

     enum LightnessType{
         I,  //(R+G+B)/2
         V , // max(R, G; B)
         L, //max(R, G, B) +  min(R, G, B) /2
         Y, //  0.30R + 0.59G + 0.11B
         NOTYET,
     }
     Bitmap_R32G32B32 lightness(LightnessType type){
        Bitmap_R32G32B32 newbitmap = new Bitmap_R32G32B32(this.w, this.h);
        newbitmap.fillAll(new ColorBase(0,0,0));
        // float Lmaxx=Float.MIN_VALUE;
        // float Lminx=Float.MAX_VALUE;
        float[] Lminx = {Float.MAX_VALUE};
        float[] Lmaxx = {Float.MIN_VALUE};
        
        if(type == LightnessType.I) {
            
            
            Fill_1FunctionColorBase<Integer, ColorBase> op=(ipixel, base)->{
                
                float I =( base.c0 +  base.c1+base.c2 )/3.f;
                Lmaxx[0] =  Math.max(I, Lmaxx[0]);
                Lminx[0] =  Math.min(I, Lminx[0]);
                I=Clamp(I,0, 1.f);
                return new ColorBase(I, I, I);
            };
             this.fillAll(op, newbitmap);
        }else if(type == LightnessType.V){
            Fill_1FunctionColorBase<Integer, ColorBase> op=(ipixel, base)->{
                float V = Math.max(base.c0, Math.max(base.c1,base.c2));
                Lmaxx[0] =  Math.max(V, Lmaxx[0]);
                Lminx[0] =  Math.min(V, Lminx[0]);
                V=Clamp(V,0, 1.f);
                return new ColorBase(V,V, V);
            };
             this.fillAll(op, newbitmap);


        }
        else if(type == LightnessType.L){
            Fill_1FunctionColorBase<Integer, ColorBase> op=(ipixel, base)->{
                float Lmax = Math.max(base.c0, Math.max(base.c1,base.c2));
                float Lmin = Math.min(base.c0, Math.min(base.c1,base.c2));
                Lmaxx[0] =  Math.max(Lmax, Lmaxx[0]);
                Lminx[0] =  Math.min(Lmin, Lminx[0]);
                Lmax=Clamp(Lmax,0, 1.f);
                Lmin=Clamp(Lmin,0, 1.f);
                float L = (Lmax+Lmin)/2.f;
                return new ColorBase(L,L,L);
            };
             this.fillAll(op, newbitmap);
        }
        else if(type == LightnessType.Y){
            
            Fill_1FunctionColorBase<Integer, ColorBase> op=(ipixel, base)->{
                
                float Y =( base.c0*0.2126f +  base.c1*0.7152f+base.c2*0.0722f );
                Lmaxx[0] =  Math.max(Y, Lmaxx[0]);
                Lminx[0] =  Math.min(Y, Lminx[0]);
                Y=Clamp(Y,0, 1.f);
                return new ColorBase(Y, Y, Y);
            };
             this.fillAll(op, newbitmap);
        }

        
        newbitmap.lightnessType = type;
        newbitmap.Lmax = Lmaxx[0];
        newbitmap.Lmin = Lminx[0];
        
        return newbitmap;
        
    }
    //luminance
    Bitmap_R32G32B32 Y(){
        return this.lightness(LightnessType.Y);
    }
    Bitmap_R32G32B32 Luminance(){
        return this.lightness(LightnessType.Y);
    }
    ColorBase Mean(){
        
            ColorBase acc = new ColorBase(0,0,0);
            Fill_1FunctionColorBaseVoid<Integer, ColorBase> op=(ipixel, base)->{
                acc.c0+= base.c0;
                acc.c1+= base.c1;
                acc.c2+= base.c2;
                
            };
            this.fillAll(op);
            acc.c0/=(float)(this.w*this.h);
            acc.c1/=(float)(this.w*this.h);
            acc.c2/=(float)(this.w*this.h);
                
             
             return acc;
        
    }
    ColorBase LogMean(){
        
        ColorBase acc = new ColorBase(0,0,0);
        Fill_1FunctionColorBaseVoid<Integer, ColorBase> op=(ipixel, base)->{
            float delta = 1e-6f;
            
            acc.c0+= Math.log(base.c0+delta);
            acc.c1+= Math.log(base.c1+delta);
            acc.c2+= Math.log(base.c2+delta);
            
        };
        this.fillAll(op);
        acc.c0/=(float)(this.w*this.h);
        acc.c1/=(float)(this.w*this.h);
        acc.c2/=(float)(this.w*this.h);
        acc.c0 =  TMO.expf(acc.c0);
        acc.c1= TMO.expf(acc.c1);
        acc.c2 = TMO.expf(acc.c2);

         
         return acc;
    
}

    //  histogram 
    // float[]  histogram(int channel, int nbuckets){
    //     if(channel==-1){
    //         return  histogram(nbuckets);
    //     }else{
    //         Bitmap_R32G32B32 newbitmap = new Bitmap_R32G32B32(this.w, this.h);
    //         newbitmap.channel(0);
            
    //        newbitmap.fillAll(new ColorBase(0,0,0));
    //        return null;
    //     }
        
    // }

    Histogram  histogram(int nbuckets){
        Histogram histogram = new Histogram(nbuckets, this);
         
        Bitmap_R32G32B32 newbitmap= this.Y(); 

        Fill_1FunctionColorBase<Integer, ColorBase> op=(ipixel, base)->{      
             float fbucket = (float)Math.floor(base.c0*(float)(nbuckets-1));

             int ibucket = (int)(fbucket);
             histogram.set(ibucket);
             
            return new ColorBase(); // for nothing
        };
        newbitmap.fillAll(op);
        return histogram;
    }
    Bitmap_R32G32B32 histogramEq(Histogram cdfHistogram){
        Bitmap_R32G32B32 newbitmap= cloneBitmap();
        Fill_1FunctionColorBaseVoid<Integer, ColorBase> op = (ipixel,base)->{
            float fbucket = (float)Math.floor(base.c0*(float)(cdfHistogram.nbuckets-1));
             int ibucket = (int)(fbucket);
             float f =  cdfHistogram.fcdf[ibucket];
             newbitmap.setPixel1d(ipixel, new ColorBase(f,f,f));

        };
        this.fillAll(op);
        return newbitmap;

    }

    // Histogram  HistogramStretching(Histogram histogram ){
        
    //     histogram.getBucketMax();
    //     histogram.getBucketMin();
    //     int nbuckets =  histogram.nbuckets;
    //     Histogram newhistogram  = new Histogram(nbuckets);
    //     for(int i = 0; i<nbuckets ; i++ ){
    //         float ff = histogram.data[i];
    //         int newbucket = (i -histogram.getBucketMin())/(histogram.getBucketMax()-histogram.getBucketMin())*nbuckets;
    //         newhistogram.set(newbucket, ff);;
    //     }
    //     return newhistogram;


    // }
// reduce the  histogram interval .
    void HistogramShrinking(){}
    //consist of add or subtract a constant value from every value of the histogram, increasing or decreasing the imagen total brighhness 
    void HistogramSliding(){}

// https://nbviewer.jupyter.org/github/gpeyre/numerical-tours/blob/master/matlab/pde_1_diffusion_linear.ipynb




//     https://es.mathworks.com/matlabcentral/fileexchange/35462-bregman-cookbook






        enum DiffFinites{
            backwarddifferences, 
            forwarddifferences
        }
       
        /*
        compute the the gradiant magitude at each pixel and store the result in a new bitmap
        .this  new bitmap is returned.
         TODO: the boundary  conditions is not yet specifie... but it is needed 
         for the next iteration of developemnt...
        */
        Bitmap_R32G32B32 gradMag(boolean nor){
            Bitmap_R32G32B32 gr = cloneBitmap();
            Bitmap_R32G32B32 bitmapdx = this.grad(1, 0);
            Bitmap_R32G32B32 bitmapdy = this.grad(1, 1);
            
            ForEach2Bitmaps2DFun_IntIntColorColorVoid<Integer> op = (i,j)->{
                float dx  = bitmapdx.getPixel(i, j).c0;
                
                float dy  = bitmapdy.getPixel(i, j).c0;
                float gradmag =  dx*dx+dy*dy;
                if(nor){
                     gradmag =  (float )Math.sqrt(Math.max(0.0, gradmag));
                }
                
                gr.setPixel(i, j, new ColorBase(gradmag, gradmag, gradmag));

            };
             

            this.forEach2Bitmaps2D(op);
            return gr;

        }
        Bitmap_R32G32B32 gradMag(){
            return this.gradMag(false);

        }
        
        /**
         * compute the gradiant over y.
         * that is, the  backward  diference between the current pixel and the pxiel-1
         */

        Bitmap_R32G32B32 gradY(){
            return this.grad(1, 1);
        }
        Bitmap_R32G32B32 gradX(){
            return this.grad(1, 0);

        }
        Bitmap_R32G32B32 grad(int dif, int dim){

            Bitmap_R32G32B32 gradx = cloneBitmap();
            

            Operation_2D_FLOAT_Function_Color<Integer, Integer, ColorBase, ColorBase> op =(x, y, base)->{
                    ColorBase dfcenter   =this.getPixel(x, y);
                    ColorBase dfx  = null;
                    if(dim==0){// x
                         dfx =  this.getPixel(x-dif, y);
                    }else if(dim==1){
                         dfx =  this.getPixel(x, y-dif);
                    }
                     ColorBase  gx = ColorBase.subst(dfcenter,dfx);
                     
                     gradx.setPixel(x, y,new ColorBase(gx.c0, gx.c1, gx.c2));
                     
                    return base;
            };
            
            this.forEach2D(op);
             return gradx;

            
        }
        Bitmap_R32G32B32 Lerp(ColorBase cMin, ColorBase cMax){
            Bitmap_R32G32B32 bitmapRes = cloneBitmap();
            ColorBase bdif =  ColorBase.subst(cMax, cMin);

            Operation_2D_FLOAT_Function_Color<Integer, Integer, ColorBase, ColorBase> op =(x, y, base)->{
                
                ColorBase cmult = new ColorBase(0,0,0);
                cmult.c0 = bdif.c0*base.c0 + cMin.c0;
                cmult.c1 = bdif.c1*base.c1+ cMin.c1;;
                cmult.c2 = bdif.c2*base.c2+ cMin.c2;;
                // ColorBase cdiv =  ColorBase.division(xminMin, bdif);
                // ColorBase cmult = ColorBase.madd( bdif,cdiv, cMin);
                
                 bitmapRes.setPixel(x, y, cmult);
                 return new ColorBase();
                    
            };
            
            this.forEach2D(op);
             return bitmapRes;

            
        }
        // the simplest and faster way to do that. but the slowly and naif way.
        Bitmap_R32G32B32 minFilter(int rad){
            Bitmap_R32G32B32 bitmapRes =cloneBitmap();
            
            ForEach2Bitmaps2DFun_IntIntColorColorVoid<Integer> op=(i,j)->{
                //gather vales from neighborhood and sort
                ArrayList<Float> listColors = new ArrayList<Float>((rad+1)+(rad+1));
                ColorBase arrayColors[] = new ColorBase[(rad+1)*(rad+1)];
                for(int yy = -rad+j; yy < j+rad; yy++ ){
                    for(int xx = -rad+i; xx < i+rad; xx++ ){
                        ColorBase base =  this.getPixel(xx,yy);
                        listColors.add(base.c0);
                        
                        




                    



                    }
                }
                
                Collections.sort(listColors);
                bitmapRes.setPixel(i, j, new ColorBase(listColors.get(0), listColors.get(0), listColors.get(0)));;
                

                
                
                
                
                
            };
            this.forEach2Bitmaps2D(op); 
            return bitmapRes;

        }
        Bitmap_R32G32B32 maxFilter(int rad){
            Bitmap_R32G32B32 bitmapRes =cloneBitmap();
            
            ForEach2Bitmaps2DFun_IntIntColorColorVoid<Integer> op=(i,j)->{
                //gather vales from neighborhood and sort
                ArrayList<Float> listColors = new ArrayList<Float>((rad+1)+(rad+1));
                ColorBase arrayColors[] = new ColorBase[(rad+1)*(rad+1)];
                for(int yy = -rad+j; yy < j+rad; yy++ ){
                    for(int xx = -rad+i; xx < i+rad; xx++ ){
                        ColorBase base =  this.getPixel(xx,yy);
                        listColors.add(base.c0);
                        
                        




                    



                    }
                }
                
                Collections.sort(listColors);
                
                bitmapRes.setPixel(i, j, new ColorBase(listColors.get(listColors.size()-1), listColors.get(listColors.size()-1), listColors.get(listColors.size()-1)));;
                

                
                
                
                
                
            };
            this.forEach2Bitmaps2D(op); 
            return bitmapRes;

        }
        Bitmap_R32G32B32 tile(int ntilesx, int ntilesy){
            Bitmap_R32G32B32 bitmapRes = new Bitmap_R32G32B32(this.w*ntilesx, this.h*ntilesy);
            int w  = this.w;
            int h = this.h;
            
            ForEach2Bitmaps2DFun_IntIntColorColorVoid<Integer> op=(i,j)->{
                int xx =i % w;
                int yy =j % h;
                ColorBase base =  this.getPixel(xx,yy);
                bitmapRes.setPixel(i, j, base);
                
                
            };
            // Fill_1Function<Integer, ColorBase> op = (i)->{
            //     int xx = i /w; 
            //     int yy = i %h; 
            //     int xold = xx % w;
            //     int yold = yy % h;
            //     ColorBase oldbase= orginalBitmap.getPixel(xx,yy);
                
            //     return oldbase;
            // };
            
            bitmapRes.forEach2Bitmaps2D(op); 
            return bitmapRes;

        
        }


        /*
        */
        Bitmap_R32G32B32 Noise(float mint, float maxt){
            Bitmap_R32G32B32 bitmapRes = cloneBitmap();
            // Fill_1FunctionColorBaseVoid<Integer, ColorBase> op = (i, base)->{
            //     return new ColorBase();
            // };
            // Fill_1FunctionColorBase<Integer, ColorBase >  op=(i)->{
            //     return  new colorBase();
                 
            // };
            Fill_1Function<Integer, ColorBase> op = (i)->{
                return new ColorBase((float)Math.random(), (float)Math.random(), (float)Math.random());
            };
            bitmapRes.foreachAll(op); 
            bitmapRes = bitmapRes.Lerp(new ColorBase(mint), new ColorBase(maxt));
            return bitmapRes;
        }
        void foreachAll(Fill_1Function<Integer, ColorBase> op){
            int npixels = this.h * this.w;
            for (int i = 0; i < npixels; i++) {
                int iptr = i * 4;
                ColorBase c = op.apply(i);
                this.fpixels[iptr + 0] = c.c0;
                this.fpixels[iptr + 1] = c.c1;
                this.fpixels[iptr + 2] = c.c2;
            }            
        }




        // void div(){

        //     Bitmap_R32G32B32 divx = cloneBitmap();
        //     Bitmap_R32G32B32 divy = cloneBitmap();
        //     Operation_2D_FLOAT_Function_Color<Integer, Integer, ColorBase, ColorBase> op =(x, y, base)->{
        //             ColorBase dfcenter   =this.getPixel(x, y);
        //              ColorBase p0 =  this.getPixel(x-1, y);
        //              ColorBase p =  this.getPixel(x, y+1);
                     
        //             //  ColorBase  gx = ColorBase.subst(dfx,dfcenter);
        //             //  ColorBase  gy = ColorBase.subst(dfy,dfcenter);
        //             //  gradx.setPixel(x, y,gx);
        //             //  grady.setPixel(x, y, gy);
        //             return new ColorBase();
        //     };
            
        //     this.forEach2D(op);

        // }


































    void getTiles(int xntile, int yntile) {
    }

    @Override
    public ColorBase getPixel(int x, int y) {
        
        if(x>=this.w||y>=this.h ||x < 0 || y<0){
            return new ColorBase(0,0,0);
        }
        int ptr = (this.w*y*4)+(x*4);
        
        float c0 =  this.fpixels[ptr+0];
        float c1 =this.fpixels[ptr+1];
        float c2 =this.fpixels[ptr+2];
        ColorBase cb = new ColorBase(c0, c1, c2);
        // this.fpixels[ptr+3];
        return cb;
    }
    @Override
    public void setPixel(int x, int y,  ColorBase base) {
        if(x>=this.w||y>=this.h){
            return;
        }
        int ptr = (this.w*y*4)+(x*4);
        
        this.fpixels[ptr+0]=base.c0;
        this.fpixels[ptr+1]=base.c1;
        this.fpixels[ptr+2]=base.c2;
        this.fpixels[ptr+3]=1.f;
        
        
    }
    
    public void setPixel(int x, int y,  float c, int channel) {
        if(x>=this.w||y>=this.h){
            return;
        }
        int ptr = (this.w*y*4)+(x*4);
        if(channel==0){
            this.fpixels[ptr+0]=c;
            this.fpixels[ptr+1]=0;
            this.fpixels[ptr+2]=0;
            this.fpixels[ptr+3]=1.f;
        }else if(channel==1){
            this.fpixels[ptr+0]=0;
            this.fpixels[ptr+1]=c;
            this.fpixels[ptr+2]=0;
            this.fpixels[ptr+3]=1.f;

        }else if(channel==2){
            this.fpixels[ptr+0]=0;
            this.fpixels[ptr+1]=0;
            this.fpixels[ptr+2]=c;
            this.fpixels[ptr+3]=1.f;
            

        }
        
        
        
    }
    
    public void setPixel1d(int  ipixel,  ColorBase base) {
        
        if(this.h*this.w<0 ||this.h*this.w> ipixel){
            // "exception"
        }
        int ptr =  ipixel*4;
        
        this.fpixels[ptr+0]=base.c0;
        this.fpixels[ptr+1]=base.c1;
        this.fpixels[ptr+2]=base.c2;
        this.fpixels[ptr+3]=1.f;
        
        
    }




}

class TEST_BITMAP_323232 {

    void TEST_MAIN_Bitmap_R32G32B32() {
        Bitmap_R32G32B32 bitmap = new Bitmap_R32G32B32(8, 8);
        float xx = 1.f;
        Fill_1Function<Integer, Float> f1fill = (x) -> {
            return xx;
        };
        Fill_2DFunctionColorRGB<Integer, Integer, ColorBase, Float> f2Colorfill = (x, y, colorBase) -> {
            if(colorBase.c0==1){}
            return new ColorBase(1,1,1);
        };
        bitmap.fillAll(f1fill);
        bitmap.fillAll2dCColorBase(f2Colorfill);

    };
}

class Bitmap_R8 extends BitmapBase {
@Override
public void  setPixel(int x, int y, ColorBase base) {
    
}
    Bitmap_R8() {
    }

    Bitmap_R8(int w, int h) {
        this.nChannels = 1;
        this.pixels = new byte[w * h * nChannels];

        this.ipixels = new int[w * h * nChannels];
        this.w = w;
        this.h = h;
    }

    Bitmap_R8(int w, int h, byte[] pixels) {
        this.nChannels = 1;
        this.pixels = pixels;
        this.ipixels = new int[w * h * nChannels];
        this.w = w;
        this.h = h;
    }

    public void setPixel(int x, int y, int[] values) {

        this.pixels[(w * x) * this.nChannels + (y * nChannels) + 0] = (byte) values[0];
        this.pixels[(w * x) * this.nChannels + (y * nChannels) + 1] = (byte) values[1];
        this.pixels[(w * x) * this.nChannels + (y * nChannels) + 2] = (byte) values[2];
    }

    public ColorBase getPixel(int x, int y) {
        float inv = 1.f / 255.f;
        byte r = this.pixels[(w * x) * this.nChannels + (y * nChannels) + 0];
        float ir = ((int) (r & 0xFF)) * inv;
        return new ColorBase(ir, ir, ir, COLOR_MODEL.COLOR_MODEL_GRAYSCALE);

        // this.pixels[(w * x) * this.nChannels + (y * nChannels) + 1] ;
        // this.pixels[(w * x) * this.nChannels + (y * nChannels) + 2] ;
    }

    public void setPixel(int x, int y, float[] values) {

    }

}

class Bitmap_RGB8 extends BitmapBase {

    @Override
    public void setPixel(int x, int y, ColorBase base) {
        
    }
    Bitmap_RGB8() {
    }
    
    Bitmap_RGB8(Bitmap_R32G32B32 bitr32g32b32) {
        this.nChannels = 3;
        this.w = bitr32g32b32.w;
        this.h = bitr32g32b32.h;
        this.pixels=new byte[bitr32g32b32.w*bitr32g32b32.h*this.nChannels];
        for (int y   = 0; y < bitr32g32b32.h; y++) {
            for(int x = 0 ; x <bitr32g32b32.w; x++){
                    ColorBase cbase = bitr32g32b32.getPixel(x, y);
                    int a = (int)(cbase.c0*255.f);
                    int b = (int)(cbase.c1*255.f);
                    int c = (int)(cbase.c2*255.f);
                    // System.out.println(a+" "+b+" "+c);
                    this.setPixel(x, y, new int[]{a, b, c});

                    
            }
        }
    }
    

    Bitmap_RGB8(int w, int h) {
        this.nChannels = 3;
        this.pixels = new byte[w * h * nChannels];

        this.ipixels = new int[w * h * nChannels];
        this.w = w;
        this.h = h;
    }

    Bitmap_RGB8(int w, int h, byte[] pxls) {
        nChannels = 3;
        this.pixels = pxls;
        this.w = w;
        this.h = h;
    }

    public void setPixel(int x, int y, int[] values) {

        
        this.pixels[(w * y) * this.nChannels + (x * nChannels) + 0]=(byte) values[0];
         this.pixels[(w * y) * this.nChannels + (x * nChannels) + 1]=(byte) values[1];
         this.pixels[(w * y) * this.nChannels + (x * nChannels) + 2]=(byte) values[2];
    }

    public ColorBase getPixel(int x, int y) {
        float inv = 1.f / 255.f;
        byte r = this.pixels[(w * y) * this.nChannels + (x * nChannels) + 0];
        byte g = this.pixels[(w * y) * this.nChannels + (x * nChannels) + 1];
        byte b = this.pixels[(w * y) * this.nChannels + (x * nChannels) + 2];
        float ir = ((int) (r & 0xFF)) * inv;
        float ig = ((int) (g & 0xFF)) * inv;
        float ib = ((int) (b & 0xFF)) * inv;
        return new ColorBase(ir, ig, ib);
        
        // this.pixels[(w * x) * this.nChannels + (y * nChannels) + 1] ;
        // this.pixels[(w * x) * this.nChannels + (y * nChannels) + 2] ;
    }

    public void setPixel(int x, int y, float[] values) {

    }

}

class BitmapIOImpl implements BitmapIO {
    BufferedImage buffer;

    final int TGA_IMAGE_DESCRIPTION_RIGHT_ORIGIN = 0x10;
    final int TGA_IMAGE_DESCRIPTION_UPPER_ORIGIN = 0x20;

    final int TGA_IMAGE_COLORMAP = 1;
    final int TGA_IMAGE_RGB = 2;
    final int TGA_IMAGE_GRAYSCALE = 3;
    final int TGA_IMAGE_COLORMAP_RLE = 9;
    final int TGA_IMAGE_RGB_RLE = 10;
    final int TGA_IMAGE_GRAYSCALE_RLE = 11;

    public Bitmap_RGB8 read_PNG(BufferedImage buffer) throws IOException {
        cmf.colors.ColorSpace.Init();
        ;
        int width = buffer.getWidth();
        int height = buffer.getHeight();
        byte[] pixels = new byte[3 * width * height];
        for (int y = 0, index = 0; y < height; y++) {
            for (int x = 0; x < width; x++, index += 3) {
                int argb = buffer.getRGB(x, height - 1 - y);
                pixels[index + 0] = (byte) (argb >> 16);
                pixels[index + 1] = (byte) (argb >> 8);
                pixels[index + 2] = (byte) argb;
            }
        }

        return new Bitmap_RGB8(width, height, pixels);

    }

    void parse_TGA_RGB(int h, int w, byte[] data, int bpp) {

    }

    public static final String intToString(int number, int groupSize) {
        StringBuilder result = new StringBuilder();

        for (int i = 31; i >= 0; i--) {
            int mask = 1 << i;
            result.append((number & mask) != 0 ? "1" : "0");

            if (i % groupSize == 0)
                result.append(" ");
        }
        result.replace(result.length() - 1, result.length(), "");

        return result.toString();
    }

    private void read_TGA_IMAGE_GRAYSCALE(InputStream fBuffer, byte[] data, int bpp, int imgdescriptor, int w, int h)
            throws IOException {
        byte[] tempBuffer = new byte[4];
        final int[] CHANNEL_INDEX = { 2, 1, 0, 3 };
        int ii = 0;
        for (int ptr = 0; ptr < data.length; ptr += bpp, ii++) {
            int x = ii % w;
            int y = ii / w;
            int ptraux = w * y + x;

            assert (ptraux == ptr);
            fBuffer.read(tempBuffer, 0, bpp);
            for (int i = 0; i < bpp; i++) {
                // int channel = CHANNEL_INDEX[i];
                data[ptraux] = tempBuffer[i];
            }

        }

    }

    // https://github.com/npedotnet/TGAReader/blob/master/src/java/TGAReader.java
    private void read_TGA_IMAGE_RGB(InputStream fBuffer, byte[] data, int bpp, int imgdescriptor, int w, int h)
            throws IOException {
        final int[] CHANNEL_INDEX = { 2, 1, 0, 3 };
        byte[] tempBuffer = new byte[4];

        int ib = (TGA_IMAGE_DESCRIPTION_RIGHT_ORIGIN & imgdescriptor)
                | (TGA_IMAGE_DESCRIPTION_UPPER_ORIGIN & imgdescriptor);
        switch (ib) {
        case 0x00:// TGA_IMAGE_DESCRIPTION_RIGHT_ORIGIN 0 ; TGA_IMAGE_DESCRIPTION_RIGHT_ORIGIN 0
        {
            int ii = 0;
            for (int ptr = 0; ptr < data.length; ptr += bpp, ii++) {
                int x = ii % w;
                int y = ii / w;
                int ptraux = w * 3 * y + x * 3;

                assert (ptraux == ptr);
                fBuffer.read(tempBuffer, 0, bpp);
                for (int i = 0; i < bpp; i++) {
                    int channel = CHANNEL_INDEX[i];
                    data[ptraux + channel] = tempBuffer[i];
                }

            }
        }
            break;

        case 0x10: // TGA_IMAGE_DESCRIPTION_RIGHT_ORIGIN active ;
                   // TGA_IMAGE_DESCRIPTION_RIGHT_ORIGIN inactive
        {
            int ii = 0;
            for (int ptr = 0; ptr < data.length; ptr += bpp, ii++) {
                int x = ii % w;
                int y = ii / w;
                // int ptraux = w*3*y+x*3;
                int ptraux = w * 3 * y + (w - x - 1) * 3;
                assert (ptraux == ptr);
                fBuffer.read(tempBuffer, 0, bpp);
                for (int i = 0; i < bpp; i++) {
                    int channel = CHANNEL_INDEX[i];
                    data[ptraux + channel] = tempBuffer[i];
                }

            }
        }
            break;
        case 0x20: // TGA_IMAGE_DESCRIPTION_RIGHT_ORIGIN inactive ;
                   // TGA_IMAGE_DESCRIPTION_RIGHT_ORIGIN active
        {
            int ii = 0;
            for (int ptr = 0; ptr < data.length; ptr += bpp, ii++) {
                int x = ii % w;
                int y = ii / w;
                // int ptraux = w*3*y+x*3;
                int ptraux = w * 3 * (h - y - 1) + x * 3;
                assert (ptraux == ptr);
                fBuffer.read(tempBuffer, 0, bpp);
                for (int i = 0; i < bpp; i++) {
                    int channel = CHANNEL_INDEX[i];
                    data[ptraux + channel] = tempBuffer[i];
                }

            }

        }
            break;

        case 0x30:// TGA_IMAGE_DESCRIPTION_RIGHT_ORIGIN 1 ; TGA_IMAGE_DESCRIPTION_RIGHT_ORIGIN 1
        {
            int ii = 0;
            for (int ptr = 0; ptr < data.length; ptr += bpp, ii++) {
                int x = ii % w;
                int y = ii / w;
                // int ptraux = w*3*y+x*3;
                int ptraux = w * 3 * (h - y - 1) + (w - x - 1) * 3;
                assert (ptraux == ptr);
                fBuffer.read(tempBuffer, 0, bpp);
                for (int i = 0; i < bpp; i++) {
                    int channel = CHANNEL_INDEX[i];
                    data[ptraux + channel] = tempBuffer[i];
                }

            }
        }
            break;
        }
        if (ib == 0) {
            // int ii=0;
            // for (int ptr = 0; ptr < data.length; ptr += bpp, ii++ ) {
            // int x = ii % w;
            // int y = ii / w;
            // // int ptraux = w*3*y+x*3;
            // int ptraux = w*3*(h-y-1)+x*3;
            // assert(ptraux==ptr) ;
            // fBuffer.read(tempBuffer, 0, bpp);
            // for (int i = 0; i < bpp; i++) {
            // int channel = CHANNEL_INDEX[i];
            // data[ptraux + channel] = tempBuffer[i];
            // }

            // }
            // for (int ptr = 0; ptr < data.length; ptr += bpp) {

            // fBuffer.read(tempBuffer, 0, bpp);
            // int c0 = tempBuffer[0] & 0xFF;
            // int c1 = tempBuffer[1] & 0xFF;
            // int c2 = tempBuffer[2] & 0xFF;
            // for (int i = 0; i < bpp; i++) {

            // int channel = CHANNEL_INDEX[i];

            // data[ptr + channel] = tempBuffer[i];
            // }

            // }
        }

    }

    ;

    final int PBM_HEADER_P = (int) 'P';
    final int PBM_HEADER_P1 = (int) '1';
    final int PBM_HEADER_P2 = (int) '2';
    final int PBM_HEADER_P3 = (int) '3';
    final int PBM_LETTER_BEGIN = (int) 'a';
    final int PBM_LETTER_END = (int) 'z';
    final int PBM_LETTER_START_UPPER = (int) 'A';
    final int PBM_LETTER_END_UPPER = (int) 'Z';
    final int PBM_START_NUMBER = (int) '0';
    final int PBM_END_NUMBER = (int) '9';
    final int PBM_LETTER_WS = (int) ' ';
    final int PBM_LETTER_EOF = (int) -1;
    final int PBM_LETTER_COMMENT = (int) '#';
    final int PBM_carriage_return = (int) '\r';
    final int PBM_line_feed = (int) '\n';

    enum TinyTokenType {
        COMMENT, CHAR,

        NUMBER, EOF, WS, NOTIMPL,

    }

    class ASCIITinyLexer {

        class TinyToken {
            TinyTokenType type;
            int ch;

            TinyToken() {
            }

            TinyToken(int ch) {
                this.ch = ch;
            }

            TinyToken(int ch, TinyTokenType type) {
                this.type = type;
                this.ch = ch;
            }

            @Override
            public String toString() {
                return String.valueOf((char) (this.ch));

            }

        }

        class TinyTokenSbuffer extends TinyToken {
            StringBuffer sbuffer;

            TinyTokenSbuffer(int ch) {
            }

            TinyTokenSbuffer(StringBuffer sbuffer) {
                this.sbuffer = sbuffer;

            }

        }

        int c;
        int cnt;
        InputStream fBuffer;

        ASCIITinyLexer(InputStream fBuffer) {
            this.cnt = 0;
            this.fBuffer = fBuffer;

        }

        boolean isLetter(int c) {
            return (c >= PBM_LETTER_BEGIN && c <= PBM_LETTER_END)
                    || (c >= PBM_LETTER_START_UPPER && c <= PBM_LETTER_END_UPPER);
        }

        boolean isNUMBER(int c) {
            return (c >= PBM_START_NUMBER && c <= PBM_END_NUMBER);
        }

        boolean isWS(int c) {
            return (PBM_LETTER_WS == c);

        }

        boolean isCOMMENT(int c) {
            return (PBM_LETTER_COMMENT == c);

        }

        boolean isCHANGELINE(int c) {
            return (PBM_carriage_return == c) || (PBM_line_feed == c);

        }

        TinyToken newStringBuffer() throws IOException {
            StringBuffer sbuffer = new StringBuffer();
            System.out.println((char) this.c);
            if (isWS(this.c)) {
                this.c = fBuffer.read();
            }
            while (isLetter(this.c)) {
                System.out.println((char) this.c);
                this.c = fBuffer.read();
                sbuffer.append(c);
            }

            return (TinyToken) (new TinyTokenSbuffer(sbuffer));

        }

        TinyToken nextToken() throws IOException {
            this.c = fBuffer.read();
            this.cnt++;
            if (isWS(this.c)) {
                this.c = fBuffer.read();
            }

            // if(isLetter(c)){
            // TinyTokenType type = TinyTokenType.CHAR;
            // return new TinyToken(c, type);
            // }
            // else
            if (isNUMBER(c)) {

                return new TinyToken(c, TinyTokenType.NUMBER);

            } else if (isWS(c)) {

                return new TinyToken(c, TinyTokenType.WS);
            } else {
                return newStringBuffer();

            }
            // return new TinyToken(c ,TinyTokenType.NOTIMPL);

        }

        void parse() throws IOException {
            ArrayList<TinyToken> listbuffer = new ArrayList<>();
            while (this.c != PBM_LETTER_EOF) {
                TinyToken tkn = this.nextToken();
                ;
                System.out.println(tkn.toString());
                listbuffer.add(tkn);

            }

        }

    }

    BitmapBase pathEasy(File f) throws IOException {
        BitmapBase newBitmap;

        BufferedReader br = new BufferedReader(new FileReader(f));

        String headeline = br.readLine();
        // 0–1 (white & black)
        boolean isP1 = headeline.equals("P1");
        boolean isP2 = headeline.equals("P2");
        if (isP2 || isP1) {
            System.out.println(br.readLine()); // comment
            String[] sDims = br.readLine().split(" ");
            int xdims = Integer.parseInt(sDims[0]);
            int ydims = Integer.parseInt(sDims[1]);
            newBitmap = new Bitmap_R8(xdims, ydims);
            // System.out.println(xdims +" "+ ydims);
            String[] srow;

            for (int y = 0; y < ydims; y++) {
                for (int x = 0; x < xdims; x++) {
                    char[] lineW = new char[1];
                    br.read(lineW);
                    char ii = lineW[0];
                    if (ii == '\n') {
                        // x--;
                        // int bucketBuf = y * xdims + x;

                        // newBitmap.ipixels[bucketBuf] = Character.getNumericValue(lineW[0]);
                        continue;
                    }
                    System.out.print(" " + Character.getNumericValue(lineW[0]) * 255);
                    int bucketBuf = y * xdims + x;
                    if (isP1) {
                        newBitmap.ipixels[bucketBuf] = Character.getNumericValue(lineW[0]);

                    } else {
                        newBitmap.ipixels[bucketBuf] = Character.getNumericValue(lineW[0]) * 255;
                    }

                }
            }
            return newBitmap;

        } else if (headeline.equals("P3")) {// 16777216 (0–255 for each RGB channel)

            return null;
        }
        return null;

    }

    public void write_PBM(BitmapBase bitmap, String filename, String typePBM) throws IOException {
        Charset ASCII = Charset.forName("US-ASCII");
        int nchannels = bitmap.nChannels;
        int h = bitmap.h;
        int w = bitmap.w;
        File file = new File(filename);
        // if (file.exists()) {
        // throw new IOException("doest exists");
        // }

        Writer writer = new OutputStreamWriter(new FileOutputStream(file), ASCII);
        if (typePBM == "P1") {
            writer.append("P1");
        } else if (typePBM == "P2") {
            writer.append("P2");
        }

        writer.append("\n");
        writer.append("# comment");
        writer.append("\n");
        writer.append("128 128");
        writer.append("\n");
        int cntFormat = 0;
        for (int y = 0; y < h; y++) {
            for (int x = 0; x < w; x++) {
                cntFormat++;

                int ptrBuf = y * w + x;
                int ich = bitmap.ipixels[ptrBuf];

                writer.append(Integer.toString(ich));
                if (cntFormat == 70) {
                    cntFormat = 0;
                    writer.append("\n");
                }
            }
        }

        writer.close();

    }
    // https://en.wikipedia.org/wiki/Netpbm_format

    public BitmapBase read_PBM(String filename) throws IOException {

        File file = new File(filename);
        if (!file.exists()) {
            throw new IOException("doest exists");
        }
        if (true) {

            return pathEasy(file);
        }
        // FileInputStream fis = new FileInputStream(filename);
        // InputStream fBuffer = new BufferedInputStream(fis);
        // ASCIITinyLexer lex = new ASCIITinyLexer(fBuffer);
        // lex.parse();

        return null;

    }

    // http://www.paulbourke.net/dataformats/tga/
    public BitmapBase read_TGA(String filename) throws IOException {

        File file = new File(filename);
        if (!file.exists()) {
            throw new IOException("doest exists");

        }

        FileInputStream fis = new FileInputStream(filename);

        InputStream fBuffer = new BufferedInputStream(fis);
        int id = fBuffer.read(); // 8bits
        int cmaptype = fBuffer.read();
        int datatype = fBuffer.read();

        // colormap info (5 bytes ignored)
        fBuffer.read();
        fBuffer.read();
        fBuffer.read();
        fBuffer.read();
        fBuffer.read();

        fBuffer.read(); // xstart, 16 bits (ignored)
        fBuffer.read();
        fBuffer.read(); // ystart, 16 bits (ignored)
        fBuffer.read();

        int w = fBuffer.read();
        w = (fBuffer.read() << 8 | w);
        int h = fBuffer.read();
        h = (fBuffer.read() << 8 | h);
        int bitsperpixel = fBuffer.read();
        int bpp = bitsperpixel / 8;

        byte[] data = new byte[bpp * w * h];

        int imgdescriptor = fBuffer.read();
        // flip y
        boolean flipy = false;
        if ((imgdescriptor & 32) == 32) {
            flipy = true;
        }
        // skip image ID if present
        if (id != 0)
            fBuffer.skip(id);
        // 0 - No image data included.
        // 1 - Uncompressed, color-mapped images.
        // 2 - Uncompressed, RGB images.
        // 3 - Uncompressed, black and white images.
        BitmapBase bitmap = null;
        switch (datatype) {
        case TGA_IMAGE_COLORMAP:
            break;
        case TGA_IMAGE_RGB:
            read_TGA_IMAGE_RGB(fBuffer, data, bpp, imgdescriptor, w, h);

            bitmap = new Bitmap_RGB8(w, h, data);
            break;
        case TGA_IMAGE_GRAYSCALE:

            read_TGA_IMAGE_GRAYSCALE(fBuffer, data, bpp, imgdescriptor, w, h);

            bitmap = new Bitmap_R8(w, h, data);
            break;

        case TGA_IMAGE_GRAYSCALE_RLE:
        case TGA_IMAGE_RGB_RLE:
        case TGA_IMAGE_COLORMAP_RLE:
            break;
        default: {
            throw new IOException("");
        }
        }

        return bitmap;

    }

    public BitmapBase read_JPEG(BufferedImage buffer) throws IOException {
        cmf.colors.ColorSpace.Init();
        ;

        int width = buffer.getWidth();
        int height = buffer.getHeight();
        byte[] pixels = new byte[3 * width * height];
        for (int y = 0, index = 0; y < height; y++) {
            for (int x = 0; x < width; x++, index += 3) {
                int argb = buffer.getRGB(x, height - 1 - y);

                byte br = (byte) (argb >> 16);
                byte bg = (byte) (argb >> 8);
                byte bb = (byte) argb;

                pixels[index + 0] = (byte) (argb >> 16);
                pixels[index + 1] = (byte) (argb >> 8);
                pixels[index + 2] = (byte) argb;
            }
        }

        boolean applyRgbtoLinear = true;
        if (applyRgbtoLinear) {
            for (int i = 0; i < width * height; i++) {
                int offset = i * 3;

                pixels[offset] = cmf.colors.ColorSpace.rgbtoLinear(pixels[offset], cmf.colors.ColorSpace.trafos);
                pixels[offset + 1] = cmf.colors.ColorSpace.rgbtoLinear(pixels[offset + 1],
                        cmf.colors.ColorSpace.trafos);
                pixels[offset + 2] = cmf.colors.ColorSpace.rgbtoLinear(pixels[offset + 2],
                        cmf.colors.ColorSpace.trafos);

            }
        }

        java.awt.color.ColorSpace cs = java.awt.color.ColorSpace.getInstance(java.awt.color.ColorSpace.CS_sRGB);
        float[] crgb = new float[] { 1.f, 1.f, 1.f };
        float[] cxyz = cs.fromCIEXYZ(crgb);

        // gamma correct
        return new Bitmap_RGB8(width, height, pixels);

    }

    @Override
    public BitmapBase write(String filename, BitmapBase bitmaBase) throws IOException {
        write_Png(bitmaBase, "png_test.png");
        return null;

    }

    public void write_Png(BitmapBase bitmaBase, String filename) throws IOException {
        int width = bitmaBase.getWidth();
        int height = bitmaBase.getHeight();
        int nChannels = bitmaBase.getnChannels();
        BufferedImage image;
        if (nChannels == 1) {
            image = new BufferedImage(width, height, BufferedImage.TYPE_BYTE_GRAY);
        } else {// (nChannels ==3)
            image = new BufferedImage(width, height, BufferedImage.TYPE_INT_RGB);
        }

        WritableRaster raster = image.getRaster();
        byte[] data = bitmaBase.pixels;

        for (int y = 0; y < height; y++) {
            for (int x = 0; x < width; x++) {

                if (nChannels == 1) {
                    int ir = (int) data[(width * nChannels * y) + nChannels * x];
                    raster.setPixel(x, height - y - 1, new int[] { ir });
                } else if (nChannels == 3) {
                    // int ir = (int) data[(width * nChannels * y) + nChannels * x];
                    // int ig = (int) data[(width * nChannels * y) + (x * nChannels + 1)];
                    // int ib = (int) data[(width * nChannels * y) + (x * nChannels + 2)];
                     byte ir = (byte) data[(width * nChannels * y) + nChannels * x];        
                     byte ig = (byte) data[(width * nChannels * y) + (x * nChannels + 1)];
                     byte ib = (byte) data[(width * nChannels * y) + (x * nChannels + 2)];


                     raster.setPixel(x, height - y - 1,
                        new int[] { (int) (ir & 0xFF), (int) (ig & 0xFF), (int) (ib & 0xFF) });
                    // raster.setPixel(x, height - y - 1, new int[] { ir, ig, ib });
                    

                }

            }
        }

        File output = new File(filename);
        ImageIO.write(image, "png", output);
    }

    public void write_JPEG(BitmapBase bitmaBase, String filename) throws IOException {
        int width = ((Bitmap_RGB8) bitmaBase).getWidth();
        int height = ((Bitmap_RGB8) bitmaBase).getHeight();
        int nChannels = ((Bitmap_RGB8) bitmaBase).getnChannels();
        BufferedImage image = new BufferedImage(width, height, BufferedImage.TYPE_INT_RGB);
        WritableRaster raster = image.getRaster();
        byte[] data = ((Bitmap_RGB8) bitmaBase).pixels;

        boolean applyLinearToRgb = true;
        if (applyLinearToRgb) {
            for (int i = 0; i < width * height; i++) {
                int offset = i * 3;

                data[offset] = cmf.colors.ColorSpace.lineartoRgb(data[offset], cmf.colors.ColorSpace.trafos);
                data[offset + 1] = cmf.colors.ColorSpace.lineartoRgb(data[offset + 1], cmf.colors.ColorSpace.trafos);
                data[offset + 2] = cmf.colors.ColorSpace.lineartoRgb(data[offset + 2], cmf.colors.ColorSpace.trafos);

            }
        }

        for (int y = 0; y < height; y++) {
            for (int x = 0; x < width; x++) {

                byte ir = data[(width * nChannels * y) + nChannels * x];
                byte ig = data[(width * nChannels * y) + (x * nChannels + 1)];
                byte ib = data[(width * nChannels * y) + (x * nChannels + 2)];

                raster.setPixel(x, height - y - 1,
                        new int[] { (int) (ir & 0xFF), (int) (ig & 0xFF), (int) (ib & 0xFF) });
            }
        }

        File output = new File(filename);
        ImageIO.write(image, "jpeg", output);

    }
    public BitmapBase write_PNG(String filename) throws IOException {
        File file = new File(filename);
        BitmapBase bitmap = null;
        buffer = ImageIO.read(file);
        bitmap = read_PNG(buffer);
        return bitmap;

    }


    @Override
    public BitmapBase read(String filename) throws IOException {
        File file = new File(filename);
        BitmapBase bitmap = null;
        if (file.getAbsolutePath().endsWith("png")) {
            buffer = ImageIO.read(file);
            bitmap = read_PNG(buffer);
        } else if (file.getAbsolutePath().endsWith("jpg")) {
            buffer = ImageIO.read(file);
            bitmap = read_JPEG(buffer);
        }
        return bitmap;

    }

}


 




 class TMO{

    static float log10(float x){
         return (float)Math.log10((double)x);

    }
    static float expf(float x){
        return (float)Math.exp((double)x);

   }
    

    enum ExpositionType{
        ManualBased, 
        LinearBased, 
        SaturatedBased_Manual, 
        StandardOutput_Manual , 


    }
    
    static float log2(float x){
        return (float)( Math.log(x) / Math.log(2));
     }
     static float powf(float a, float b){
        return (float)Math.pow((double)a, (double)b);
     }
    static class FilmSettings{
        final float middleGray = 0.18f;
        final float keyValue = 0.115f;
        final float ManualExposureValue = -16.f;
        FilmSettings(ISORatings iSORatings, ShutterSpeeds shutterSpeeds, FStops fstopAperture){
            this.iSORatings = iSORatings;
            this.shutterSpeeds = shutterSpeeds;
            this.fStopAperture = fstopAperture;
        }
        ISORatings iSORatings;
        ShutterSpeeds shutterSpeeds;
        FStops  fStopAperture;

        /*
https://en.wikipedia.org/wiki/Exposure_value#/media/File:Exposure_program_chart.gif
        */
        float EV(ExpositionType expositionType, float lumAvg){
            if(expositionType==ExpositionType.LinearBased){
                lumAvg = (float)Math.max((double)lumAvg, .000001);
                float flinearExposure = keyValue / lumAvg;
                return TMO.log2(keyValue/flinearExposure);
                
            }else if(expositionType==ExpositionType.SaturatedBased_Manual){

                float N_velo =  ShutterSpeedValue_(shutterSpeeds);
                float ISO =  ISO_(iSORatings);
                float ffstopAperture = ApertureFNumber_(this.fStopAperture );
                float maxLum =(7800.0f/65.f)*(ffstopAperture *ffstopAperture )/(N_velo*ISO);
                return TMO.log2(1.f/maxLum);

            }else if(expositionType==ExpositionType.StandardOutput_Manual){ // 


                float N_velo =  ShutterSpeedValue_(this.shutterSpeeds);
                float ISO =  ISO_(this.iSORatings);
                float ffstopAperture = ApertureFNumber_(this.fStopAperture );
                float lumAvgSOM =(1000.0f / 65.0f)*(ffstopAperture *ffstopAperture )/(N_velo*ISO);
                return TMO.log2(middleGray/lumAvgSOM);
                
            }else if(expositionType == ExpositionType.ManualBased){
                return ManualExposureValue;
            }
            return Float.NaN;
            
        

        }


    }    

    enum  ISORatings

	{
		ISO100 ,
		ISO200 ,
		ISO400 ,
		ISO800 ,

	
    };
    static Map<ISORatings, Integer> mapISORatings = new HashMap<ISORatings, Integer>();
    static void   initISORatings(){
        mapISORatings.put(ISORatings.ISO100, 0);
        mapISORatings.put(ISORatings.ISO200 ,1);
        mapISORatings.put(ISORatings.ISO400 ,2);
        mapISORatings.put(ISORatings.ISO800 ,3);
        

    }
	static  float  ISO_(ISORatings iSORating)
	{
        if(mapISORatings.size()==0){
            initISORatings();
        } 
    
		 float ISOValues[] =
		{
			100.0f, 200.0f, 400.0f, 800.0f
        };
        int  idx = mapISORatings.get(iSORating);
        return ISOValues[idx];
    }
    




	enum  ShutterSpeeds
	{
		ShutterSpeed1Over1 ,
		ShutterSpeed1Over2 ,
		ShutterSpeed1Over4 ,
		ShutterSpeed1Over8 ,
		ShutterSpeed1Over15,
		ShutterSpeed1Over30,
		ShutterSpeed1Over60,
		ShutterSpeed1Over125,
		ShutterSpeed1Over250,
		ShutterSpeed1Over500,
		ShutterSpeed1Over1000 ,
		ShutterSpeed1Over2000 ,
		ShutterSpeed1Over4000 ,


	};
    static Map<ShutterSpeeds, Integer> mapShutterSpeeds = new HashMap<ShutterSpeeds, Integer>();
    static void initMap(){
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over1, 0);
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over2 ,1);
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over4 ,2);
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over8 ,3);
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over15 ,4);
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over60 ,5);
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over125 ,6);
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over250 ,7);
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over500 ,8);
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over1000 ,9);
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over2000 ,10);
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over4000 ,11);

    }


	 static float ShutterSpeedValue_( ShutterSpeeds shutterSpeed)
	{
        if(mapShutterSpeeds.size()==0){
            initMap();
        }
		  float ShutterSpeedValues[] =
		{
			1.0f / 1.0f, 1.0f / 2.0f, 1.0f / 4.0f, 1.0f / 8.0f, 1.0f / 15.0f, 1.0f / 30.0f,
			1.0f / 60.0f, 1.0f / 125.0f, 1.0f / 250.0f, 1.0f / 500.0f, 1.0f / 1000.0f, 1.0f / 2000.0f, 1.0f / 4000.0f,
		};

        int  idx = mapShutterSpeeds.get(shutterSpeed);
		return ShutterSpeedValues[idx];
	}












    enum  FStops
	{
		FStop1Point8 ,
		FStop2Point0 ,
		FStop2Point2 ,
		FStop2Point5 ,
		FStop2Point8 ,
		FStop3Point2 ,
		FStop3Point5 ,
		FStop4Point0 ,
		FStop4Point5 ,
		FStop5Point0 ,
		FStop5Point6 ,
		FStop6Point3 ,
		FStop7Point1 ,
		FStop8Point0 ,
		FStop9Point0 ,
		FStop10Point0 ,
		FStop11Point0 ,
		FStop13Point0 ,
		FStop14Point0 ,
		FStop16Point0 ,
		FStop18Point0 ,
		FStop20Point0 ,
		FStop22Point0 ,

		
    };
    static Map<FStops, Integer> mapFStopsAperture = new HashMap<FStops, Integer>();
    static void initMapFStopsAperture(){
        
        mapFStopsAperture.put(FStops.FStop1Point8 ,0);
		mapFStopsAperture.put(FStops.FStop2Point0 ,1);
		mapFStopsAperture.put(FStops.FStop2Point2 ,2);
		mapFStopsAperture.put(FStops.FStop2Point5 ,3);
		mapFStopsAperture.put(FStops.FStop2Point8 ,4);
		mapFStopsAperture.put(FStops.FStop3Point2 ,5);
		mapFStopsAperture.put(FStops.FStop3Point5 ,6);
		mapFStopsAperture.put(FStops.FStop4Point0 ,7);
		mapFStopsAperture.put(FStops.FStop4Point5 ,8);
		mapFStopsAperture.put(FStops.FStop5Point0 ,9);
		mapFStopsAperture.put(FStops.FStop5Point6 ,10);
		mapFStopsAperture.put(FStops.FStop6Point3 ,11);
		mapFStopsAperture.put(FStops.FStop7Point1 ,12);
		mapFStopsAperture.put(FStops.FStop8Point0 ,13);
		mapFStopsAperture.put(FStops.FStop9Point0 ,14);
		mapFStopsAperture.put(FStops.FStop10Point0 ,15);
		mapFStopsAperture.put(FStops.FStop11Point0 ,16);
		mapFStopsAperture.put(FStops.FStop13Point0 ,17);
		mapFStopsAperture.put(FStops.FStop14Point0 ,18);
		mapFStopsAperture.put(FStops.FStop16Point0 ,19);
		mapFStopsAperture.put(FStops.FStop18Point0 ,21);
		mapFStopsAperture.put(FStops.FStop20Point0 ,22);
		mapFStopsAperture.put(FStops.FStop22Point0 ,23);
    }


	static  float ApertureFNumber_(FStops apertureSize)
	{

        if(mapFStopsAperture.size()==0){
            initMapFStopsAperture();
        }
		  float FNumbers[] =
		{
			1.8f, 2.0f, 2.2f, 2.5f, 2.8f, 3.2f, 3.5f, 4.0f, 4.5f, 5.0f, 5.6f, 6.3f, 7.1f, 8.0f,
			9.0f, 10.0f, 11.0f, 13.0f, 14.0f, 16.0f, 18.0f, 20.0f, 22.0f
		};

        int idx =  mapFStopsAperture.get(apertureSize);    

		return FNumbers[idx];
	}




    /**
     * file:///C:/Users/cmfdez/Source/Repos/App1/App1/PostProcessToneMap.h
     * 
    
// Fstops

	enum class FStops
	{
		FStop1Point8 = 0,
		FStop2Point0 = 1,
		FStop2Point2 = 2,
		FStop2Point5 = 3,
		FStop2Point8 = 4,
		FStop3Point2 = 5,
		FStop3Point5 = 6,
		FStop4Point0 = 7,
		FStop4Point5 = 8,
		FStop5Point0 = 9,
		FStop5Point6 = 10,
		FStop6Point3 = 11,
		FStop7Point1 = 12,
		FStop8Point0 = 13,
		FStop9Point0 = 14,
		FStop10Point0 = 15,
		FStop11Point0 = 16,
		FStop13Point0 = 17,
		FStop14Point0 = 18,
		FStop16Point0 = 19,
		FStop18Point0 = 20,
		FStop20Point0 = 21,
		FStop22Point0 = 22,

		NumValues
	};


	inline float ApertureFNumber_(FStops ApertureSize)
	{
		static const float FNumbers[] =
		{
			1.8f, 2.0f, 2.2f, 2.5f, 2.8f, 3.2f, 3.5f, 4.0f, 4.5f, 5.0f, 5.6f, 6.3f, 7.1f, 8.0f,
			9.0f, 10.0f, 11.0f, 13.0f, 14.0f, 16.0f, 18.0f, 20.0f, 22.0f
		};


		return FNumbers[uint64_t(ApertureSize)];
	}




    enum  ISORatings

	{
		ISO100 = 0,
		ISO200 = 1,
		ISO400 = 2,
		ISO800 = 3,

	
    };
    Map<ISORatings, Integer> mapISORatings = new HashMap<ISORatings, Integer>();
    void initISORatings(){
        mapISORatings.put(ShutterSpeeds.ShutterSpeed1Over1, 0);
        mapISORatings.put(ShutterSpeeds.ShutterSpeed1Over2 ,1);
    }
	float  ISO_(ISORatings ISORating)
	{
		 float ISOValues[] =
		{
			100.0f, 200.0f, 400.0f, 800.0f
		};


		return ISOValues[uint64_t(ISORating)];
    }
    



	enum  ShutterSpeeds
	{
		ShutterSpeed1Over1 ,
		ShutterSpeed1Over2 ,
		ShutterSpeed1Over4 ,
		ShutterSpeed1Over8 ,
		ShutterSpeed1Over15,
		ShutterSpeed1Over30,
		ShutterSpeed1Over60,
		ShutterSpeed1Over125,
		ShutterSpeed1Over250,
		ShutterSpeed1Over500,
		ShutterSpeed1Over1000 ,
		ShutterSpeed1Over2000 ,
		ShutterSpeed1Over4000 ,


	};
    Map<ShutterSpeeds, Integer> mapShutterSpeeds = new HashMap<ShutterSpeeds, Integer>();
    void initMap(){
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over1, 0);
        mapShutterSpeeds.put(ShutterSpeeds.ShutterSpeed1Over2 ,1);
    }


	 float ShutterSpeedValue_( ShutterSpeeds shutterSpeed)
	{
        if(mapShutterSpeeds!=null){
            initMap();
        }
		  float ShutterSpeedValues[] =
		{
			1.0f / 1.0f, 1.0f / 2.0f, 1.0f / 4.0f, 1.0f / 8.0f, 1.0f / 15.0f, 1.0f / 30.0f,
			1.0f / 60.0f, 1.0f / 125.0f, 1.0f / 250.0f, 1.0f / 500.0f, 1.0f / 1000.0f, 1.0f / 2000.0f, 1.0f / 4000.0f,
		};

        int  idx = mapShutterSpeeds.get(shutterSpeed);
		return ShutterSpeedValues[idx];
	}

    static void  TMO_Logarithmic(){}
    static void  TMO_Gamma(){}
    static void  TMO_Reinhard(){}
    static void  TMO_Drago(){}
    static void  TMO_Exponential(){}
    static void  TMO_Logaritmic(){}
    static void  TMO_Normalize(){}
    static void  TMO_WardGlobal(){}
    static void  TMO_WardLocal(){}
    static void  TMO_Schlick(){}
    static void  TMO_CG_FILMALU(){}
    static void  TMO_CG_HEJL2015(){}
    static void  TMO_CG_HALO(){}
    
		 */



        

        interface DataTmo{
            int getType();

        }
    
        static class LogarithmicData implements DataTmo{
            @Override
            public int getType() {
                return 0;
            }
            LogarithmicData(){
                this.k = 1;
                this.q = 1;

            }
            LogarithmicData(float q,float k){
                this.k = k;
                this.q = q;

            }
            float q;
            float k;
        }

        static Bitmap_R32G32B32  TMO_Logarithmic(final Bitmap_R32G32B32 bitmap, final LogarithmicData logarithmicData ){
            // Math.log10((float)x);
            float Lmax=  bitmap.Luminance().Max().c0;
            Bitmap_R32G32B32  newbitmap = bitmap.cloneBitmap();
            Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
                ColorBase b = new ColorBase();
                float Lold =  colorBase.Lum();
                float den =(float)Math.log10((double)(1.f+Lmax*logarithmicData.k));
                float num =TMO.log10( 1.f+ Lold *logarithmicData.q);
                float Lnew = num/den;
                colorBase  = ColorBase.multbyscalar(colorBase, Lnew);
                colorBase = ColorBase.divbyscalar(colorBase, Lold);
                newbitmap.setPixel(x, y, colorBase);
                return b;
            };
            bitmap.forEach2D(op);
            
            return newbitmap ;
        }
        
        static class ExponentialData  implements DataTmo{
            @Override
            public int getType() {
                return 1;
            }
            ExponentialData(){
                this.k = 1;
            

            }
            ExponentialData(float k){
                this.k = k;
            }
            
            float k;
        }
        
        static class ReinhardData  implements DataTmo{
            
            @Override
            public int getType() {
                return 2;
            }
            ReinhardData(){}
            ReinhardData(float Lwa,float WhitePoint){
                this.Lwa   = Lwa;
                this.WhitePoint    = WhitePoint;
            }
            float ReinhardWhitePoint(float LlogMax, float LglogMin ){
                this.WhitePoint = 1.5f*TMO.powf(2, LlogMax-LglogMin-5.f);;
                return this.WhitePoint;

            }
            float ReinhardAlpha( float LglogMin, float LlogMax , float lavg){
                float L2Avg =  TMO.log2(lavg+1e-7f);
               float e =  (2.0f*L2Avg-LglogMin-LlogMax)/(LlogMax-LglogMin);

               this.alpha =  .18f*powf(4.f, e);
               return this.alpha;
            }
            float alpha;
            float Lwa;
            float WhitePoint;
            
        }


        
        static Bitmap_R32G32B32  TMO_Exponential(final Bitmap_R32G32B32 bitmap, final ExponentialData exponentialData ){
            // world luminance  logaritmic media aproximation 
             float Lwavg=  bitmap.Luminance().LogMean().c0;
            Bitmap_R32G32B32  newbitmap = bitmap.cloneBitmap();
            Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
                ColorBase b = new ColorBase();
                float Lold =  colorBase.Lum();
                float Lnew  =1.f-  TMO.expf((-exponentialData.k * Lold / Lwavg ));
                colorBase  =  ColorBase.ChangeLum(colorBase, Lnew, Lold);
                newbitmap.setPixel(x, y, colorBase);
                return b;
            };
            bitmap.forEach2D(op);

            return newbitmap ;
        }





        static Bitmap_R32G32B32  TMO_Reinhard(final Bitmap_R32G32B32 bitmap, final ReinhardData reinhardData ){
            // world luminance  logaritmic media aproximation 
            Bitmap_R32G32B32 Lbitmap = bitmap.Luminance();
             float Lwavg= Lbitmap.LogMean().c0;
             
              
             float Llogmax= Lbitmap.Log2Lmax();
             float Llogmin =Lbitmap.Log2Lmin();

             float reinhardWP =  reinhardData.ReinhardWhitePoint(Llogmax, Llogmin);
             float reinhardWP2 = reinhardWP*reinhardWP;
             float reinhardAlpha =  reinhardData.ReinhardAlpha(Llogmin, Llogmax,Lwavg);

            Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{ 
                     
                     ColorBase Lold =  colorBase.LumColor();
                     //( Alpha * Lold)/Lwa;
                     Lold = ColorBase.multbyscalar(Lold, reinhardAlpha);
                     ColorBase Ladapt = ColorBase.divbyscalar(Lold, Lwavg);
                     return  Ladapt;

            };

            Matrix.clearConsole();
            Lbitmap.forEach2D(op);
            Lbitmap.print();
            Bitmap_R32G32B32 LscaleBitmap =  Lbitmap.deepCpyBitmap();
            Bitmap_R32G32B32 Ladaptden =  Lbitmap.deepCpyBitmap();
            
            Ladaptden.add2D(1.f);
            





            // (1 + (Lscaled / pWhite^2)))
            Lbitmap.div2D(reinhardWP2);
            
            Lbitmap.print();
            
            // 1 + Lscaled / pWhite^2
            Lbitmap.add2D(1.f);
            
            
            Lbitmap.print();
            Matrix.clearConsole();


            Bitmap_R32G32B32  Lnum = Bitmap_R32G32B32.multByComponent(LscaleBitmap, Lbitmap);
            Lnum .print();
            Ladaptden.print();


            // Ld = (Lscaled .* (1 + Lscaled / pWhite^2)) ./ (1 + L_adapt);
            Bitmap_R32G32B32 Lnew = Bitmap_R32G32B32.divByComponent(Lnum, Ladaptden);
            Lnew.print();
            Bitmap_R32G32B32 newBitmapChaceLum = Bitmap_R32G32B32.changeLuminance(bitmap,Lbitmap, Lnew);
            
            

          

            return newBitmapChaceLum;
        }

        


        static void ToneMapping(final Bitmap_R32G32B32 bitmap,final DataTmo dataTmo ){
            switch (dataTmo.getType()) {
                case 0:
                     LogarithmicData logarithmicData=  (LogarithmicData) dataTmo;
                     Bitmap_R32G32B32 bitmapOut = TMO.TMO_Logarithmic(bitmap, logarithmicData);
                     bitmapOut.print();

                    break;

                case 1:
                    ExponentialData exponentialData=  (ExponentialData) dataTmo;
                    Bitmap_R32G32B32 bitmapOutExp = TMO.TMO_Exponential(bitmap, exponentialData);
                    bitmapOutExp.print();
                   break;
                case 2:
                   ReinhardData  reinhardData = (ReinhardData)dataTmo;
                   Bitmap_R32G32B32 bitmapOutreinhardData = TMO.TMO_Reinhard(bitmap, reinhardData);
                   bitmapOutreinhardData.print();;
                  break;
                default:
                    break;
            }

        }


}









// https://github.com/fpsunflower/sunflow/blob/15fa9c6cc6729934181bb877e67f1d1c13679f89/src/org/sunflow/image/readers/JPGBitmapReader.java
public class Bitmap {

    public static void IMAGE_TEST() {

        // TEST_BITMAP_323232 test_BITMAP_323232 = new TEST_BITMAP_323232();
        // test_BITMAP_323232.TEST_MAIN_Bitmap_R32G32B32();
        
       BitmapIOImpl BitmapIO = new BitmapIOImpl();
{
    

        
    
    System.out.println("");
    try{
        BufferedImage buffer;
        buffer = ImageIO.read(new File("Venice01.png"));

        Bitmap_RGB8 r8g8b8 =  BitmapIO.read_PNG(buffer);

//         Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32(r8g8b8);


        Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32(32, 32);

        Operation_2D_FLOAT_Function_Color<Integer, Integer,ColorBase,  ColorBase > op = (x, y, colorBase )->{
            ColorBase b = new ColorBase();
            float fx =  (float)x;
            b.c0 = fx/32;
            b.c1 = fx/32;
            b.c2 = fx/32;
            return b;
        };
        
        bitmapR32G32B32.forEach2D(op);
        // bitmapR32G32B32.print(32,32);
        Bitmap_R32G32B32 bitmapR32G32B32Lum =  bitmapR32G32B32.Luminance();
        bitmapR32G32B32Lum.print();
        float mean = bitmapR32G32B32Lum.Mean().c0;
         float Lmax = bitmapR32G32B32Lum.Max().c0;
        
        TMO.FilmSettings filmSettings =  new TMO.FilmSettings(TMO.ISORatings.ISO100,  TMO.ShutterSpeeds.ShutterSpeed1Over1000, TMO.FStops.FStop1Point8);
        float EVStd =  filmSettings.EV(TMO.ExpositionType.LinearBased, mean);
        float EVSBM =  filmSettings.EV(TMO.ExpositionType.SaturatedBased_Manual, mean);
        float EVSOM =  filmSettings.EV(TMO.ExpositionType.StandardOutput_Manual, mean);
        float EVManual =  filmSettings.EV(TMO.ExpositionType.ManualBased, mean);
        float mStd =  (float)Math.pow(2., EVStd);

        float mSBM =  (float)Math.pow(2., EVSBM);
        float mSOM =  (float)Math.pow(2., EVSOM);
        float mManual =  (float)Math.pow(2., 0.f);
        

        TMO.LogarithmicData logarithmicData = new TMO.LogarithmicData(1,1);
        TMO.ExponentialData exponentialData = new  TMO.ExponentialData();
        TMO.ReinhardData reinhardData= new  TMO.ReinhardData();
        
        
        Matrix.clearConsole();

        System.out.println(" reinhardData");
        {
            TMO.ToneMapping(bitmapR32G32B32, (DataTmo)reinhardData);
        }
        System.out.println(" exponential");
        {
            TMO.ToneMapping(bitmapR32G32B32, (DataTmo)exponentialData);
        }
        


        
        
        
        


         Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapR32G32B32);
         BitmapIO.write_Png(r8g8b8_out, "Venice01Copy.png");

    }catch (Exception e) {
        System.err.println(e + " " + e.getMessage());


    }



}

        
        System.out.println(" grain");
        try{

            Bitmap_R32G32B32 pbase= new Bitmap_R32G32B32(32, 32);
            Bitmap_R32G32B32 ptexture =pbase.pnoise_texture();
            ptexture.print();


        }catch(Exception e){
            System.err.println(e + " " + e.getMessage());
        }



        

        try{
          

         Bitmap_R32G32B32 filterBase = new Bitmap_R32G32B32(8,8);

         Fill_1FunctionColorBase<Integer, ColorBase > opfill=(i, base)->{
             return new ColorBase(i,i,i);
         };
         filterBase.fillAll(opfill);
         filterBase.print();
         
         Bitmap_R32G32B32 filterBaseRes =  filterBase.minFilter(2);
         filterBaseRes.print();
         Bitmap_R32G32B32 filterBaseResMax =  filterBase.maxFilter(2);
         filterBaseResMax.print();;
            Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8(filterBase);
            //BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");
           System.out.println("END");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }

System.out.println(" tile");
        try{
          

         Bitmap_R32G32B32 tile = new Bitmap_R32G32B32(4,4);

         Fill_1FunctionColorBase<Integer, ColorBase > opfill=(i, base)->{
             return new ColorBase(i,i,i);
         };
          tile.fillAll(opfill);
         tile.print();

         Bitmap_R32G32B32 newtile = tile.tile(2,2);
         newtile.print();
            Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( newtile);
            //BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");
           System.out.println("END");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }

        System.out.println(" noisy");

        try{
          

         Bitmap_R32G32B32 noise = new Bitmap_R32G32B32(8,8);
         noise = noise.Noise(2.f, 10.00f);
         noise.Max().print();
         noise.Min().print();
         noise.print();
             Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( noise);
            //BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");
           System.out.println("END");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }

        System.out.println(" grad");



        try{


         BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
         Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32((Bitmap_RGB8)bitmapr8g8b8);

          Bitmap_R32G32B32 bitmapR32G32B32_Y =  new Bitmap_R32G32B32(8,8);
          bitmapR32G32B32_Y.fillAll(new ColorBase(2,2,2));
          
        
        
          Bitmap_R32G32B32 bitmapY =  bitmapR32G32B32_Y.gradMag();
          bitmapY.print();  
          
          

          // Bitmap_R32G32B32 gradx = bitmapR32G32B32_Y.gradX();

        //   Bitmap_R32G32B32 gradx = bitmapR32G32B32_Y.grad();
        //    ColorBase cMax =  gradx.Max();
        //    ColorBase cMin =  gradx.Min();
        //    Bitmap_R32G32B32 gradxlerp =  gradx.Lerp(cMin, cMax) ;
        //   Bitmap_R32G32B32 gradxblur =  gradxlerp.gaussianSlowfilter(4.f);

            




             
             

             
             Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapY);
            BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");
           System.out.println("END");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }

        
        try{


         BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
         Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32((Bitmap_RGB8)bitmapr8g8b8);

          Bitmap_R32G32B32 bitmapR32G32B32_Y =  new Bitmap_R32G32B32(8,8);
          bitmapR32G32B32_Y.fillAll(new ColorBase(2,2,2));
          bitmapR32G32B32_Y.setPixel(4,4,new ColorBase(2,2,2));
        //   bitmapR32G32B32_Y.setPixel(4,54,new ColorBase(1,1,1));
        
          Bitmap_R32G32B32 bitmapY =  bitmapR32G32B32_Y.grad(1, 1);
          bitmapY.print();  
          
          

          // Bitmap_R32G32B32 gradx = bitmapR32G32B32_Y.gradX();

        //   Bitmap_R32G32B32 gradx = bitmapR32G32B32_Y.grad();
        //    ColorBase cMax =  gradx.Max();
        //    ColorBase cMin =  gradx.Min();
        //    Bitmap_R32G32B32 gradxlerp =  gradx.Lerp(cMin, cMax) ;
        //   Bitmap_R32G32B32 gradxblur =  gradxlerp.gaussianSlowfilter(4.f);

            




             
             

             
             Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapY);
            BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");
           System.out.println("END");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }
        System.out.println(" gauss filter");

        






        try{


         BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
         Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32((Bitmap_RGB8)bitmapr8g8b8);

          Bitmap_R32G32B32 bitmapR32G32B32_Y =  new Bitmap_R32G32B32(128,128);
          bitmapR32G32B32_Y.fillAll(new ColorBase(0,0,0));
          bitmapR32G32B32_Y.setPixel(54,54,new ColorBase(1,1,1));
          bitmapR32G32B32_Y.setPixel(4,54,new ColorBase(1,1,1));

          Bitmap_R32G32B32 bitmapY =  bitmapR32G32B32_Y.lanczosfilter(5,2.f);
          //bitmapY.print();
          

          // Bitmap_R32G32B32 gradx = bitmapR32G32B32_Y.gradX();

        //   Bitmap_R32G32B32 gradx = bitmapR32G32B32_Y.grad();
        //    ColorBase cMax =  gradx.Max();
        //    ColorBase cMin =  gradx.Min();
        //    Bitmap_R32G32B32 gradxlerp =  gradx.Lerp(cMin, cMax) ;
        //   Bitmap_R32G32B32 gradxblur =  gradxlerp.gaussianSlowfilter(4.f);

            




             
             

             
             Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapY);
            BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");
           System.out.println("END");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }





        System.out.println(" gauss filter");

        
        try{


         BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
         Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32((Bitmap_RGB8)bitmapr8g8b8);

          Bitmap_R32G32B32 bitmapR32G32B32_Y =  new Bitmap_R32G32B32(128,128);
          bitmapR32G32B32_Y.fillAll(new ColorBase(0,0,0));
          bitmapR32G32B32_Y.setPixel(54,54,new ColorBase(1,1,1));
          bitmapR32G32B32_Y.setPixel(4,54,new ColorBase(1,1,1));

          Bitmap_R32G32B32 bitmapY =  bitmapR32G32B32_Y.gaussfilter(5,.5f);
          //bitmapY.print();
          

          // Bitmap_R32G32B32 gradx = bitmapR32G32B32_Y.gradX();

        //   Bitmap_R32G32B32 gradx = bitmapR32G32B32_Y.grad();
        //    ColorBase cMax =  gradx.Max();
        //    ColorBase cMin =  gradx.Min();
        //    Bitmap_R32G32B32 gradxlerp =  gradx.Lerp(cMin, cMax) ;
        //   Bitmap_R32G32B32 gradxblur =  gradxlerp.gaussianSlowfilter(4.f);

            




             
             

             
             Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapY);
            BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");
           System.out.println("END");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }






        System.out.println("grad  eq etc");
        System.out.println(" ");

        
        try{


         BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
         Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32((Bitmap_RGB8)bitmapr8g8b8);

          Bitmap_R32G32B32 bitmapR32G32B32_Y = bitmapR32G32B32.Y();
          Bitmap_R32G32B32 bitmapY =  bitmapR32G32B32_Y.gaussianSlowfilter(1.272f);
          

          // Bitmap_R32G32B32 gradx = bitmapR32G32B32_Y.gradX();

        //   Bitmap_R32G32B32 gradx = bitmapR32G32B32_Y.grad();
        //    ColorBase cMax =  gradx.Max();
        //    ColorBase cMin =  gradx.Min();
        //    Bitmap_R32G32B32 gradxlerp =  gradx.Lerp(cMin, cMax) ;
        //   Bitmap_R32G32B32 gradxblur =  gradxlerp.gaussianSlowfilter(4.f);

            




             
             

             
             Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapY);
            BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");
           System.out.println("END");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }
        System.out.println("grad  eq etc");

        
        try{

            Histogram histogram = new Histogram(32);
            Histogram.HistogramFunction<Float> fun =(x)->{
                float sigma=.1f;
                x=x*2-1.f;
                float inv = 1.f/((float)Math.sqrt(2.0* Math.PI)*sigma);
                float ff = (float)Math.exp(-(x*x)/(sigma*sigma*2.f));
                return ff*inv;
            };
            histogram.createFunction(fun);
            histogram.getBucketMax();
            histogram.getBucketMin();
            histogram.HistogramStretching();
            // BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
            // Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32((Bitmap_RGB8)bitmapr8g8b8);
            // Bitmap_R32G32B32 bitmapR32G32B32_Y = bitmapR32G32B32.Y();
            // Bitmap_R32G32B32  newBitmap = bitmapR32G32B32_Y.histogramEq(histogram) ;



             
             

             
        //    Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( newBitmap);
        //    BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");
           System.out.println("END");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }
        


        
        // System.out.println("histogram  eq etc");

        
        try{
            float[] fbucketArray;
        Histogram histogram = null;
            // BufferedImage buffer;
             BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
            
            Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32((Bitmap_RGB8)bitmapr8g8b8);
            
            
            Bitmap_R32G32B32 bitmapR32G32B32_Y = bitmapR32G32B32.Y();
             histogram  =   bitmapR32G32B32_Y.histogram(8);
             

             int imax= histogram.getBucketMax();
             int imin= histogram.getBucketMin();
             
             histogram.normalize();;
              histogram.cdf();

              Bitmap_R32G32B32  newBitmap = bitmapR32G32B32.histogramEq(histogram) ;

             /**/
             
             

             System.out.println("END");
//            Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapR32G32B32Canvas);
 //           BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }
        
        System.out.println("histogram etc");

        float[] fbucketArray;
        Histogram histogram = null;
        try{
            // BufferedImage buffer;
            // BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
            BitmapBase bitmapr8g8b8 = new Bitmap_RGB8(8,8);
            Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32((Bitmap_RGB8)bitmapr8g8b8);
            bitmapR32G32B32.fillAll(new ColorBase(0,0,0));
            bitmapR32G32B32.setPixel(0,0, new ColorBase(.1f,.1f,.1f));
            Bitmap_R32G32B32 bitmapR32G32B32_Y = bitmapR32G32B32.Y();
             histogram  =   bitmapR32G32B32_Y.histogram(8);
             
             int imax= histogram.getBucketMax();
             int imin= histogram.getBucketMin();
             histogram.normalize();;
              histogram.cdf();
              Bitmap_R32G32B32  newBitmap = bitmapR32G32B32.histogramEq(histogram) ;

             
             

             System.out.println("END");
//            Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapR32G32B32Canvas);
 //           BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }
        


        
        System.out.println("contrast etc");


        try{
            // BufferedImage buffer;
            BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
            Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32((Bitmap_RGB8)bitmapr8g8b8);
            Bitmap_R32G32B32 bitmapR32G32B32Canvas =  bitmapR32G32B32.lightness(LightnessType.I);
            Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapR32G32B32Canvas);
            BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }
        System.out.println("gaussianSlow filter");


        try{
            // BufferedImage buffer;
            BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
            Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32((Bitmap_RGB8)bitmapr8g8b8);
            Bitmap_R32G32B32 bitmapR32G32B32Canvas =  bitmapR32G32B32.gaussianSlowfilter(1.6f);
            Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapR32G32B32Canvas);
            BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }




        System.out.println("median filter");
        try{
            // BufferedImage buffer;
            BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
            Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32((Bitmap_RGB8)bitmapr8g8b8);
            Bitmap_R32G32B32 bitmapR32G32B32Canvas =  bitmapR32G32B32.medianfilter();
            Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapR32G32B32Canvas);
            BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }




       
        
        System.out.println("jpeg to jpeg");
        try{
            // BufferedImage buffer;
            BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
            


//                Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8((Bitmap_R32G32B32) bitmapr8g8b8);
                 // BitmapIO.write_Png(r8g8b8_out, "png_test_out.png");
                BitmapIO.write_JPEG(bitmapr8g8b8, "jpeg_test_out.jpeg");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }



        
        System.out.println("convolves");
        try{
            // BufferedImage buffer;
            BitmapBase bitmapr8g8b8 = BitmapIO.read("images.jpg");
            
           Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32(10,10);

           bitmapR32G32B32.fillAll(new ColorBase(1, 1, 1));
           // bitmapR32G32B32.setPixel(1, 1, new ColorBase(0,0,0));
            bitmapR32G32B32.print();

            
           float filter[][]={
            {1.f,1.f, 1.f, 1.f,1.f},
            {1.f,1.f, 1.f, 1.f, 1.f},
            {1.f,1.f, 0.f, 1.f, 1.f},
            {1.f,1.f, 1.f, 1.f, 1.f},
            {1.f,1.f, 1.f, 1.f, 1.f},
        };
            int filterWidth = 5;
            int filterHeight =5;
            // float invFilterA =  1.f/(filterHeight*filterWidth);
            // for(int y = 0; y < filterHeight; y++){
            //     for(int x = 0;x < filterWidth; x++){
            //         filter[y][x]*=invFilterA;

            //     }
            // }

             Bitmap_R32G32B32 bitmapR32G32B32Canvas = bitmapR32G32B32.convolve(filter, filterWidth , filterHeight);
             bitmapR32G32B32Canvas.print();


               Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapR32G32B32Canvas);
                 // BitmapIO.write_Png(r8g8b8_out, "png_test_out.png");
                BitmapIO.write_JPEG(r8g8b8_out, "jpeg_test_out.jpeg");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }





        System.out.println("rotate");
        try{
            BufferedImage buffer;
            buffer = ImageIO.read(new File("png_test.png"));
            Bitmap_RGB8 r8g8b8 =  BitmapIO.read_PNG(buffer);
            Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32(r8g8b8);
            
            
            Bitmap_R32G32B32 bitmapR32G32B32Canvas = bitmapR32G32B32.rotate(50, 50, 45.f, new ColorBase(0,0,0));


             Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapR32G32B32Canvas);
             BitmapIO.write_Png(r8g8b8_out, "png_test_out.png");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }




        System.out.println("crop");
        try{
            BufferedImage buffer;
            buffer = ImageIO.read(new File("png_test.png"));
            Bitmap_RGB8 r8g8b8 =  BitmapIO.read_PNG(buffer);
            Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32(r8g8b8);
            
            
            Bitmap_R32G32B32 bitmapR32G32B32Canvas = bitmapR32G32B32.crop(10,10,100, 100,new ColorBase(0,0,0), ORIGIN_COORDS.BOTTOM_LEFT);


             Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapR32G32B32Canvas);
             BitmapIO.write_Png(r8g8b8_out, "png_test_out.png");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }








        // geo ops
        System.out.println("translate");
        try{
            BufferedImage buffer;
            buffer = ImageIO.read(new File("png_test.png"));
            Bitmap_RGB8 r8g8b8 =  BitmapIO.read_PNG(buffer);
            Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32(r8g8b8);
            
            
            Bitmap_R32G32B32 bitmapR32G32B32Canvas =bitmapR32G32B32.translate(10, 0,  WRAP_MODE.BLACK, ORIGIN_COORDS.BOTTOM_LEFT);

            Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapR32G32B32Canvas);
            BitmapIO.write_Png(r8g8b8_out, "png_test_out.png");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }
        
        System.out.println("fill, add , remove");
        try{
            BufferedImage buffer;
            buffer = ImageIO.read(new File("png_test.png"));
            Bitmap_RGB8 r8g8b8 =  BitmapIO.read_PNG(buffer);
            Bitmap_R32G32B32 bitmapR32G32B32 = new Bitmap_R32G32B32(r8g8b8);
            bitmapR32G32B32.mult2D(.1f);
            bitmapR32G32B32.div2D(0.1f);
            bitmapR32G32B32.add2D(.1f);
            Bitmap_R32G32B32 bitmapR32G32B32Canvas = new Bitmap_R32G32B32(256, 256);
            bitmapR32G32B32Canvas.fillAll(new ColorBase(0, 0, 0));
            bitmapR32G32B32Canvas.add2D(bitmapR32G32B32);

            Bitmap_RGB8 r8g8b8_out  =  new  Bitmap_RGB8( bitmapR32G32B32Canvas);
            BitmapIO.write_Png(r8g8b8_out, "png_test_out.png");

        }catch (Exception e) {
            System.err.println(e + " " + e.getMessage());


        }
        
        System.out.println("1200");


        // BPM
        try {
            BitmapBase bitmapBase = BitmapIO.read_PBM("tga_test\\grayscaletestPBM.pbm");
            BitmapIO.write_PBM(bitmapBase, "tga_test\\grayscaletestPBM_OUT.pbm", "P1");

        } catch (Exception e) {
            System.err.println(e + " " + e.getMessage());

        }

        // TGA
        try {

            BitmapBase bitmap = BitmapIO.read_TGA("tga_test\\grayscaletest2.tga");
            // BitmapBase bitmapRGB = BitmapIO.read_TGA("tga_test\\flag_b24.tga");
            // BitmapBase bitmapRGB = BitmapIO.read_TGA("tga_test\\ftest.tga");
            BitmapIO.write_Png(bitmap, "png_test_1.png");

        } catch (Exception e) {
            System.err.println(e + " " + e.getMessage());
        }

        // JPG
        try {
            BitmapBase bitmap = BitmapIO.read("images.jpg");

            BitmapIO.write_JPEG(bitmap, "jpeg_test_out.jpg");
        } catch (Exception e) {
            System.err.println(e + " " + e.getMessage());
        }

        // BitmapIOImpl pngBitmap = new BitmapIOImpl();
        // Bitmap_RGB8 outImg = new Bitmap_RGB8(255, 255);
        // int[] color = new int[3];
        // int [] color2 = new int[]{112,122,122};

        // outImg.setPixel(128,128, color2);
        // outImg.setPixel(128,118, color2);
        // outImg.setPixel(18,118, color2);

        // try {
        // // BitmapBase bitmap = pngBitmap.read("e0_c01.png");
        // pngBitmap.write("", outImg);
        // // int h = bitmap.h;

        // } catch (IOException e) {
        // System.out.println(e);
        // }

        return;
    }
}
