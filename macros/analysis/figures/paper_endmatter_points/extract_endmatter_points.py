#!/usr/bin/env python3
# extract_endmatter_points.py
#
# Purpose: read the model curves and the external data points (PHENIX, ATLAS, CMS) out of the four
#   vector-PDF figures J. Nagle made for the PPG14 Letter on 2026-12-23, so that the End Matter and
#   supplement figures can be redrawn with the corrected sPHENIX and p+p results
#   (macros paper_endmatter_*.C). The calculations are not re-run.
# Inputs: the directory that holds the four crops
#   nagle_lhc_dxj_raa_20261223.pdf, nagle_xscape_eloss_modules_20261223.pdf,
#   nagle_hybrid_raa_20261223.pdf, nagle_pp_xscape_showers_20261223.pdf
# Outputs: <outdir>/{lhc_dxj_raa,xscape_eloss_modules,hybrid_raa,pp_xscape_showers}.txt
# Method: the crops are ROOT plots written as vector PDF. Every band, box, step line and marker is a
#   path with exact page coordinates (pymupdf get_drawings). The axis calibration comes from the
#   tick marks of each frame (constants below, page units, y downward). Drawing indices were
#   identified by color and position against a render of each crop; the md5 of the crop is written
#   into each file so a changed crop is noticed.
# Precision: path coordinates are exact to about 0.01 pt, i.e. better than 0.001 in Delta<x_J>,
#   R_AA or density. Statistical bars hidden under a marker are written as 0 (flag 1): they are
#   smaller than the marker radius (given in the header).
# Usage: python3 -I extract_endmatter_points.py <crop_dir> <outdir>
import sys, os, hashlib
import pymupdf

crop_dir, outdir = sys.argv[1], sys.argv[2]

def load( name ):
    path = os.path.join( crop_dir, name )
    md5 = hashlib.md5( open( path, "rb" ).read() ).hexdigest()
    return pymupdf.open( path )[0].get_drawings(), md5

def verts( d ):
    return [ ( it[1].x, it[1].y ) for it in d["items"] if it[0] == "l" ] + \
           [ ( d["items"][-1][2].x, d["items"][-1][2].y ) ]

def ys_at( d, x, tol = 0.3 ):
    return sorted( set( round( v[1], 3 ) for v in verts( d ) if abs( v[0] - x ) < tol ) )

def rect_of( d ):
    r = d["items"][0][1]
    return r.x0, r.y0, r.x1, r.y1

def is_col( c, ref, tol = 0.01 ):
    return c is not None and all( abs( a - b ) < tol for a, b in zip( c, ref ) )

def markers( dr, x0, x1, y0, y1 ):
    out = []
    for d in dr:
        if d["type"] != "f" or not is_col( d.get( "fill" ), ( 0, 0, 0 ) ):
            continue
        if not any( it[0] == "c" for it in d["items"] ):
            continue
        r = d["rect"]
        cx, cy = 0.5 * ( r.x0 + r.x1 ), 0.5 * ( r.y0 + r.y1 )
        if x0 < cx < x1 and y0 < cy < y1:
            out.append( ( round( cx, 2 ), round( cy, 2 ), 0.5 * ( r.y1 - r.y0 ) ) )
    return sorted( set( out ) )

def bars( dr, x, cy, r, tol = 0.05 ):
    # stat bars are short vertical strokes that start at the marker and point away from it
    ys = []
    for d in dr:
        if d["type"] != "s" or not is_col( d.get( "color" ), ( 0, 0, 0 ) ) or ( d.get( "width" ) or 0 ) < 0.4:
            continue
        for it in d["items"]:
            if it[0] != "l" or abs( it[1].x - x ) > tol or abs( it[2].x - x ) > tol:
                continue
            ya, yb = sorted( ( it[1].y, it[2].y ) )
            if yb - ya > 60 or ( abs( ya - cy ) > r + 0.6 and abs( yb - cy ) > r + 0.6 ):
                continue
            ys += [ ya, yb ]
    return ( min( ys ), max( ys ) ) if ys else None

def phenix_points( dr, ptx, ry, fx0, fx1, fy0, fy1 ):
    # markers that sit inside a gray correlated-syst box (legend markers have no box)
    out = []
    for m in markers( dr, fx0, fx1, fy0, fy1 ):
        bx = None
        for d in dr:
            if d["type"] == "f" and len( d["items"] ) == 1 and d["items"][0][0] == "re" and is_col( d.get( "fill" ), ( 0.471, 0.471, 0.471 ), 0.01 ):
                x0, y0, x1, y1 = rect_of( d )
                if x0 < m[0] < x1 and y0 <= m[1] <= y1 and x1 - x0 < 10:
                    bx = ( y0, y1 )
        if bx is None:
            continue
        b = bars( dr, m[0], m[1], m[2] )
        st = ( 0.0, 0.0, 1 ) if b is None else ( ry( m[1] ) - ry( b[1] ), ry( b[0] ) - ry( m[1] ), 0 )
        out.append( ( ptx( m[0] ), ry( m[1] ), st[0], st[1], ry( m[1] ) - ry( bx[1] ), ry( bx[0] ) - ry( m[1] ), st[2] ) )
    return out

def write( name, md5, header, sections ):
    with open( os.path.join( outdir, name ), "w" ) as f:
        f.write( "# Source: J. Nagle's figure of 2026-12-23 (crop %s, md5 %s)\n" % ( crop_name[name], md5 ) )
        f.write( "# Method: vector PDF path coordinates (pymupdf), calibrated on the frame ticks;\n" )
        f.write( "#   extract_endmatter_points.py in this directory. Precision about 0.01 pt (< 0.001 in the units below).\n" )
        for h in header:
            f.write( "# " + h + "\n" )
        for title, cols, rows in sections:
            f.write( "@ %s\n# %s\n" % ( title, cols ) )
            for r in rows:
                f.write( " ".join( "%.4f" % v if isinstance( v, float ) else str( v ) for v in r ) + "\n" )
    print( "Wrote", os.path.join( outdir, name ) )

crop_name = {
    "lhc_dxj_raa.txt"          : "nagle_lhc_dxj_raa_20261223.pdf",
    "xscape_eloss_modules.txt" : "nagle_xscape_eloss_modules_20261223.pdf",
    "hybrid_raa.txt"           : "nagle_hybrid_raa_20261223.pdf",
    "pp_xscape_showers.txt"    : "nagle_pp_xscape_showers_20261223.pdf",
}

# ---------------- LHC panel (b): Delta<x_J> vs hadron R_AA, Pb+Pb 5.02 TeV ----------------
dr, md5 = load( crop_name["lhc_dxj_raa.txt"] )
rx = lambda x : ( x - 35.62 ) / 174.05          # R_AA of hadrons, 14 < pT < 29 GeV
dy = lambda y : -( y - 47.13 ) / 411.9          # Delta<x_J>
band = verts( dr[741] )                       # 12 vertices: upper edge right to left, lower edge left to right
n = len( band ) // 2
up, lo = band[:n], band[n:][::-1]
rows = [ ( rx( u[0] ), dy( l[1] ), dy( u[1] ) ) for u, l in zip( up, lo ) ]
def box( d ):
    x0, y0, x1, y1 = rect_of( d )
    return ( rx( x0 ), rx( x1 ), dy( y1 ), dy( y0 ) )
boxes = {}
for i, d in enumerate( dr ):
    if d["type"] not in ( "f", "fs" ) or len( d["items"] ) != 1 or d["items"][0][0] != "re":
        continue
    r = d["rect"]
    if not ( 35 < r.x0 < 210 and 3 < r.y0 < 167 ):
        continue
    c = d.get( "fill" )
    for key, ref in ( ( "hybridc_kappa0p404", ( 0.235, 0.549, 0.863 ) ), ( "hybridc_kappa0p60", ( 0.039, 0.196, 0.51 ) ),
                      ( "jewel", ( 0.118, 0.588, 0.314 ) ), ( "data_atlas_cms", ( 0.471, 0.471, 0.471 ) ) ):
        if is_col( c, ref ) and r.width < 40 and r.height < 40:
            boxes[key] = box( d )
mk = markers( dr, 35.62, 209.67, 3.88, 166.58 )
write( "lhc_dxj_raa.txt", md5,
       [ "Panel (b): LHC, Pb+Pb 5.02 TeV, 0-10%, 158 < pT,1 < 178 GeV, R = 0.4.",
         "x = R_AA of charged hadrons, 14 < pT < 29 GeV; y = Delta<x_J> (Pb+Pb - p+p).",
         "Data: ATLAS dijet x_J and CMS h+- R_AA, as drawn in his figure (not re-derived from the publications).",
         "His legend lists X-SCAPE MATTER+LBT, but no X-SCAPE object is drawn in this panel." ],
       [ ( "hybridc_band_kappa0_to_0p60", "raa dxj_low dxj_high (band of Hybrid-C over kappa_sc 0 to 0.60)", rows ),
         ( "boxes", "name raa_low raa_high dxj_low dxj_high", [ ( k, ) + v for k, v in sorted( boxes.items() ) ] ),
         ( "data_point", "raa dxj (marker inside the ATLAS/CMS box; no stat bar drawn)", [ ( rx( m[0] ), dy( m[1] ) ) for m in mk if boxes["data_atlas_cms"][0] < rx( m[0] ) < boxes["data_atlas_cms"][1] ] ) ] )

# ---------------- X-SCAPE energy-loss modules ----------------
dr, md5 = load( crop_name["xscape_eloss_modules.txt"] )
xc = [ 59.83, 104.57, 149.32, 194.06 ]        # class centers 50-90, 30-50, 10-30, 0-10
cls = [ "50-90", "30-50", "10-30", "0-10" ]
dyl = lambda y : -( y - 37.89 ) / 475.6
left = []
for name, ids in ( ( "matter_lbt", ( 60, ) ), ( "lbt_qhat_noQ2", ( 126, 127 ) ), ( "matter_martini", ( 128, ) ), ( "matter_adscft", ( 131, ) ) ):
    rr = []
    for c, x in zip( cls, xc ):
        ys = sum( ( ys_at( dr[i], x ) for i in ids ), [] )
        rr.append( ( c, dyl( max( ys ) ), dyl( min( ys ) ) ) )
    left.append( ( "dxj_" + name, "class dxj_low dxj_high", rr ) )
ptx = lambda x : 6.0 + ( x - 344.23 ) / 11.305
ry  = lambda y : ( 177.43 - y ) / 167.06
xp = [ 361.18, 372.49, 383.79, 400.75, 423.36, 445.97, 479.88 ]
right = []
for name, ids in ( ( "matter_lbt", ( 382, ) ), ( "lbt_qhat_noQ2", ( 430, 431 ) ), ( "matter_adscft", ( 432, ) ) ):
    rr = []
    for x in xp:
        ys = sum( ( ys_at( dr[i], x ) for i in ids ), [] )
        rr.append( ( ptx( x ), ry( max( ys ) ), ry( min( ys ) ) ) )
    right.append( ( "raa_" + name, "pt raa_low raa_high (charged hadrons, 0-10%)", rr ) )
mk = markers( dr, 327.27, 508.15, 2.01, 177.43 )
pts = phenix_points( dr, ptx, ry, 327.27, 508.15, 2.01, 177.43 )
write( "xscape_eloss_modules.txt", md5,
       [ "Left: Delta<x_J> (Au+Au - p+p) per centrality class, R = 0.3 dijets, from X-SCAPE with four energy-loss modules.",
         "Right: R_AA of charged hadrons in 0-10% Au+Au from the same calculations (MATTER+MARTINI not drawn there),",
         "  and PHENIX pi0 R_AA as drawn in his figure (box = correlated syst; the 12% global uncertainty is not shown).",
         "The stale sPHENIX boxes of his left panel are not extracted. Marker half-height %.4f in R_AA." % ( mk[0][2] / 167.06 ) ],
       left + right + [ ( "phenix_pi0_0-10", "pt raa stat_low stat_high sys_low sys_high stat_hidden_flag", pts ) ] )

# ---------------- Hybrid-C hadron R_AA, 0-10% and 10-30% ----------------
dr, md5 = load( crop_name["hybrid_raa.txt"] )
ry = lambda y : ( 211.86 - y ) / 199.63
panels = { "0-10" : ( 52.97, 13.505, 32.71, 248.83 ), "10-30" : ( 312.09, 13.508, 291.83, 507.96 ) }
secs = []
for pn, ( x6, s, fx0, fx1 ) in panels.items():
    ptx = lambda x : 6.0 + ( x - x6 ) / s
    for key, ref in ( ( "kappa0p404", ( 0.235, 0.549, 0.863 ) ), ( "kappa0p60", ( 0.039, 0.196, 0.51 ) ) ):
        rr = []
        for d in dr:
            if d["type"] == "f" and len( d["items"] ) == 1 and d["items"][0][0] == "re" and is_col( d.get( "fill" ), ref ):
                x0, y0, x1, y1 = rect_of( d )
                if fx0 < x0 < fx1 and x1 - x0 > 20 and min( abs( ptx( x0 ) - e ) for e in ( 5, 7, 10, 14 ) ) < 0.01:
                    rr.append( ( ptx( x0 ), ptx( x1 ), ry( y1 ), ry( y0 ) ) )
        secs.append( ( "hybridc_%s_%s" % ( key, pn ), "pt_low pt_high raa_low raa_high (charged hadrons)", sorted( set( rr ) ) ) )
    pts = phenix_points( dr, ptx, ry, fx0, fx1, 2.25, 211.86 )
    secs.append( ( "phenix_pi0_" + pn, "pt raa stat_low stat_high sys_low sys_high stat_hidden_flag", pts ) )
write( "hybrid_raa.txt", md5,
       [ "Hybrid-C charged-hadron R_AA in Au+Au 200 GeV per pT bin (edges 5, 7, 10, 14, 20 GeV), kappa_sc = 0.404 (LHC fit) and 0.60.",
         "Boxes cover T_c of 145 to 170 MeV and the statistical errors (his caption).",
         "PHENIX pi0 R_AA as drawn in his figure (box = correlated syst)." ],
       secs )

# ---------------- p+p x_J from X-SCAPE showers and PYTHIA ----------------
dr, md5 = load( crop_name["pp_xscape_showers.txt"] )
yv = lambda y : ( 202.82 - y ) / 38.553
xe = [ 0.28, 0.336, 0.403, 0.483, 0.579, 0.695, 0.834, 1.0 ]
rows = []
names = [ ( 72, "xscape_default" ), ( 73, "xscape_start_scale_halved" ), ( 74, "xscape_pythia_shower" ),
          ( 75, "xscape_no_fsr" ), ( 76, "pythia8_monash" ) ]
hs = {}
for i, nm in names:
    v = verts( dr[i] )
    hs[nm] = [ yv( v[2 * k][1] ) for k in range( 7 ) ]
for k in range( 7 ):
    rows.append( ( xe[k], xe[k + 1] ) + tuple( hs[nm][k] for _, nm in names ) )
write( "pp_xscape_showers.txt", md5,
       [ "p+p 200 GeV, R = 0.3, 30 < pT,1 < 43.2 GeV, pT,2 > 10.1 GeV: (1/N_pair) dN_pair/dx_J per x_J bin.",
         "His bin edges are the analysis edges rounded (0.28 0.34 0.40 0.48 0.58 0.70 0.83 1.0); the analysis edges are written.",
         "Mean x_J in his legend: default 0.723, start scale halved 0.777, PYTHIA shower 0.737, no FSR 0.798, Monash 0.753;",
         "  statistical uncertainty 0.004-0.005 (his caption). The stale p+p data of his figure are not extracted." ],
       [ ( "xj_density", "xj_low xj_high " + " ".join( nm for _, nm in names ), rows ) ] )
