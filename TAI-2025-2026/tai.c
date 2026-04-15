#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "limace.h"
#include "tai.h"

#define DEBOGAGE
#ifdef DEBOGAGE
#define DEBUG fprintf(stderr,"Fichier %s, ligne %d\n",__FILE__,__LINE__);
#else
#define DEBUG
#endif


/*
 * Conversion d'une image couleur en une image de niveaux de gris
 * I = round(0.299*R + 0.587*G + 0.114*B)
 */
Image RGB2Gray(Image Im)
{
  int NbRow, NbCol, i, j;
  unsigned char **R, **G, **B, **I;
  Image Res;

  NbRow = ImNbRow(Im);
  NbCol = ImNbCol(Im);
  Res = ImAlloc(GrayLevel, NbRow, NbCol);
  if (Res == NULL) return NULL;

  R = ImGetR(Im);
  G = ImGetG(Im);
  B = ImGetB(Im);
  I = ImGetI(Res);

  for (i = 0; i < NbRow; i++)
    for (j = 0; j < NbCol; j++)
      I[i][j] = (unsigned char)round(0.299 * R[i][j] + 0.587 * G[i][j] + 0.114 * B[i][j]);

  return Res;
}


/*
 * Binarisation d'une image de niveaux de gris par seuillage global
 * Resultat = 0 si niveau de gris < seuil, 1 sinon
 */
Image Binarization(Image Im, unsigned char Threshold)
{
  int NbRow, NbCol, i, j;
  unsigned char **I, **J;
  Image Res;

  NbRow = ImNbRow(Im);
  NbCol = ImNbCol(Im);
  Res = ImAlloc(BitMap, NbRow, NbCol);
  if (Res == NULL) return NULL;

  I = ImGetI(Im);
  J = ImGetI(Res);

  for (i = 0; i < NbRow; i++)
    for (j = 0; j < NbCol; j++)
      J[i][j] = (I[i][j] < Threshold) ? 0 : 1;

  return Res;
}


/*
 * Inversion d'une image
 * BitMap : 0 <-> 1
 * GrayLevel : I -> 255 - I
 * Color : (R,G,B) -> (255-R, 255-G, 255-B)
 */
Image Inversion(Image Im)
{
  int NbRow, NbCol, i, j;
  ImageType type;
  Image Res;

  NbRow = ImNbRow(Im);
  NbCol = ImNbCol(Im);
  type = ImType(Im);
  Res = ImAlloc(type, NbRow, NbCol);
  if (Res == NULL) return NULL;

  if (type == BitMap || type == GrayLevel)
  {
    unsigned char **I = ImGetI(Im);
    unsigned char **J = ImGetI(Res);
    int maxval = (type == BitMap) ? 1 : 255;
    for (i = 0; i < NbRow; i++)
      for (j = 0; j < NbCol; j++)
        J[i][j] = (unsigned char)(maxval - I[i][j]);
  }
  else /* Color */
  {
    unsigned char **R = ImGetR(Im), **G = ImGetG(Im), **B = ImGetB(Im);
    unsigned char **Ro = ImGetR(Res), **Go = ImGetG(Res), **Bo = ImGetB(Res);
    for (i = 0; i < NbRow; i++)
      for (j = 0; j < NbCol; j++)
      {
        Ro[i][j] = (unsigned char)(255 - R[i][j]);
        Go[i][j] = (unsigned char)(255 - G[i][j]);
        Bo[i][j] = (unsigned char)(255 - B[i][j]);
      }
  }
  return Res;
}


/*
 * Calcul de l'histogramme d'une image de niveaux de gris
 * Retourne une matrice de int 1 x 256
 */
Matrix Histogram(Image Im)
{
  int NbRow, NbCol, i, j;
  unsigned char **I;
  int *h;
  Matrix Hist;

  Hist = MatCAlloc(Int, 1, 256);
  if (Hist == NULL) return NULL;

  h = *MatGetInt(Hist);
  I = ImGetI(Im);
  NbRow = ImNbRow(Im);
  NbCol = ImNbCol(Im);

  for (i = 0; i < NbRow; i++)
    for (j = 0; j < NbCol; j++)
      h[(int)I[i][j]]++;

  return Hist;
}


/*
 * Representation d'un histogramme sous forme d'une image (deja programme)
 */
Image Hist2Im(Matrix Hist, int NbLig)
{
  unsigned char **I;
  int *h, i, j, Max=0, NbCol=256, NbLig2=NbLig+25;
  Image Res;

  if (MatType(Hist) != Int) return NULL;
  NbLig2 = NbLig + 25;
  Res = ImCAlloc(GrayLevel, NbLig2, NbCol);
  if (Res == NULL) return NULL;
  h = *MatGetInt(Hist);
  for (j = 0; j < NbCol; j++)
    if (h[j] > Max) Max = h[j];
  I = ImGetI(Res);
  for (j = 0; j < 256; j++)
    for (i = NbLig-1; i >= (NbLig - NbLig*h[j]/Max); i--)
      I[i][j] = 255;
  for (j = 0; j < 256; j++)
    I[NbLig][j] = 0;
  for (i = NbLig+1; i < NbLig2; i++)
    for (j = 0; j < 256; j++)
      I[i][j] = j;
  return Res;
}


/*
 * Calcul du seuil d'Otsu
 * Maximise la variance inter-classe sigma^2_B = w0*w1*(mu0-mu1)^2
 */
unsigned char Otsu(Matrix Hist)
{
  int *h, t;
  long long N = 0;
  double sum_total = 0.0;
  double w0 = 0.0, sum0 = 0.0;
  double max_var = -1.0;
  unsigned char best_t = 0;

  h = *MatGetInt(Hist);

  for (t = 0; t < 256; t++)
  {
    N += h[t];
    sum_total += t * h[t];
  }

  /* Seuil t : classe 0 = [0, t-1], classe 1 = [t, 255] */
  for (t = 1; t <= 255; t++)
  {
    double w1, mu0, mu1, var_B;
    w0 += h[t-1];
    sum0 += (t-1) * (double)h[t-1];
    w1 = N - w0;
    if (w0 == 0.0 || w1 == 0.0) continue;
    mu0 = sum0 / w0;
    mu1 = (sum_total - sum0) / w1;
    var_B = w0 * w1 * (mu0 - mu1) * (mu0 - mu1);
    if (var_B > max_var)
    {
      max_var = var_B;
      best_t = (unsigned char)t;
    }
  }
  return best_t;
}


/*
 * Calcul de l'histogramme cumule a partir de l'histogramme
 */
Matrix Hist2CumHist(Matrix Hist)
{
  int *h, *ch, i;
  Matrix CumHist;

  CumHist = MatAlloc(Int, 1, 256);
  if (CumHist == NULL) return NULL;

  h  = *MatGetInt(Hist);
  ch = *MatGetInt(CumHist);

  ch[0] = h[0];
  for (i = 1; i < 256; i++)
    ch[i] = ch[i-1] + h[i];

  return CumHist;
}


/*
 * Application d'une transformation ponctuelle (LUT) a une image de niveaux de gris
 */
Image AppLUT(Image Im, Matrix LUT)
{
  int NbRow, NbCol, i, j;
  int *lut;
  unsigned char **I, **J;
  Image Res;

  NbRow = ImNbRow(Im);
  NbCol = ImNbCol(Im);
  Res = ImAlloc(GrayLevel, NbRow, NbCol);
  if (Res == NULL) return NULL;

  lut = *MatGetInt(LUT);
  I   = ImGetI(Im);
  J   = ImGetI(Res);

  for (i = 0; i < NbRow; i++)
    for (j = 0; j < NbCol; j++)
      J[i][j] = (unsigned char)lut[(int)I[i][j]];

  return Res;
}


/*
 * Specification d'histogramme
 * Pour chaque niveau s, trouve t tel que |CumHist[s] - DesCumHist[t]| soit minimal
 */
Matrix HistSpecif(Matrix CumHist, Matrix DesCumHist)
{
  int *ch, *dch, *lut;
  int s, t, best_t;
  long long min_diff, diff;
  Matrix LUT;

  LUT = MatAlloc(Int, 1, 256);
  if (LUT == NULL) return NULL;

  ch  = *MatGetInt(CumHist);
  dch = *MatGetInt(DesCumHist);
  lut = *MatGetInt(LUT);

  for (s = 0; s < 256; s++)
  {
    best_t = 0;
    min_diff = (long long)ch[s] - (long long)dch[0];
    if (min_diff < 0) min_diff = -min_diff;

    for (t = 1; t < 256; t++)
    {
      diff = (long long)ch[s] - (long long)dch[t];
      if (diff < 0) diff = -diff;
      if (diff < min_diff)
      {
        min_diff = diff;
        best_t = t;
      }
    }
    lut[s] = best_t;
  }
  return LUT;
}


/*
 * Verification de la validite d'un element structurant binaire (deja programme)
 */
int NotValidBinSE(Matrix StructuringElement)
{
  int **ES, NbLig, NbCol, i, j;

  if (MatType(StructuringElement) != Int)
    return SE_NOT_INT;
  NbLig = MatNbRow(StructuringElement);
  if ((NbLig % 2) != 1)
    return SE_NOT_ODD;
  NbCol = MatNbCol(StructuringElement);
  if ((NbCol % 2) != 1)
    return SE_NOT_ODD;
  ES = MatGetInt(StructuringElement);
  for (i = 0; i < NbLig; i++)
    for (j = 0; j < NbCol; j++)
      if (ES[i][j] != 0 && ES[i][j] != 1)
        return SE_NOT_BIN;
  return 0;
}


/*
 * Verification de la validite d'un element structurant ternaire (deja programme)
 */
int NotValidTernSE(Matrix StructuringElement)
{
  int **ES, NbLig, NbCol, i, j;

  if (MatType(StructuringElement) != Int)
    return SE_NOT_INT;
  NbLig = MatNbRow(StructuringElement);
  if ((NbLig % 2) != 1)
    return SE_NOT_ODD;
  NbCol = MatNbCol(StructuringElement);
  if ((NbCol % 2) != 1)
    return SE_NOT_ODD;
  ES = MatGetInt(StructuringElement);
  for (i = 0; i < NbLig; i++)
    for (j = 0; j < NbCol; j++)
      if (ES[i][j] != 0 && ES[i][j] != 1 && ES[i][j] != 2)
        return SE_NOT_TERN;
  return 0;
}


/*
 * Amincissement d'une image binaire
 * Un pixel est mis a 0 si l'element structurant ternaire correspond :
 *   ES[di][dj] == 0 : le pixel voisin doit etre 0
 *   ES[di][dj] == 1 : le pixel voisin doit etre 1
 *   ES[di][dj] == 2 : peu importe (don't care)
 * Les pixels de bord sont copies tels quels de l'image d'entree.
 */
Image Thinning(Image Im, Matrix StructuringElement)
{
  int NbRow, NbCol;
  int **ES, ESNbRow, ESNbCol, OriRow, OriCol;
  int i, j, di, dj;
  unsigned char **I, **J;
  Image Res;

  NbRow   = ImNbRow(Im);
  NbCol   = ImNbCol(Im);
  ES      = MatGetInt(StructuringElement);
  ESNbRow = MatNbRow(StructuringElement);
  ESNbCol = MatNbCol(StructuringElement);
  OriRow  = ESNbRow / 2;
  OriCol  = ESNbCol / 2;

  /* Copie de l'image : les bords seront conserves automatiquement */
  Res = ImCopy(Im);
  if (Res == NULL) return NULL;

  I = ImGetI(Im);
  J = ImGetI(Res);

  for (i = OriRow; i < NbRow - OriRow; i++)
  {
    for (j = OriCol; j < NbCol - OriCol; j++)
    {
      int match = 1;
      for (di = 0; di < ESNbRow && match; di++)
        for (dj = 0; dj < ESNbCol && match; dj++)
        {
          int val    = (int)I[i + di - OriRow][j + dj - OriCol];
          int se_val = ES[di][dj];
          if (se_val == 0 && val != 0) match = 0;
          if (se_val == 1 && val != 1) match = 0;
          /* se_val == 2 : peu importe */
        }
      if (match)
        J[i][j] = 0;
    }
  }
  return Res;
}
