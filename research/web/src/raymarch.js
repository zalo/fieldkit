// Sphere tracing of a distance field with offset / shell / gyroid / section, as a TSL colour node.
// field: { sample( p ) -> vec2( distance, cell size ) } with p relative to the domain corner.
import * as THREE from 'three/webgpu';
import { Break, Fn, If, Loop, abs, cameraPosition, clamp, cos, dot, exp, float, floor, fract, int, length, log2, max, min, mix, normalize, positionWorld, pow, reflect, select, sign, sin, smoothstep, uniform, vec2, vec3, vec4 } from 'three/tsl';

export const U = { offset: uniform( 0 ), shell: uniform( 0 ), infill: uniform( 0 ), cell: uniform( 1 ), cutN: uniform( new THREE.Vector3( 0, 1, 0 ) ), cutC: uniform( 1e9 ), mode: uniform( 0, 'int' ), pix: uniform( .001 ), iso: uniform( 1 ), h0: uniform( 1 ) };

export function raymarchMaterial( sample, size ) {

	const S = vec3( size.x, size.y, size.z ), steps = 220;
	const body = Fn( ( [ p, f ] ) => {

		const d = f.sub( U.offset ).toVar(), k = float( 6.2831853 ).div( U.cell ), q = p.mul( k ), g = abs( dot( sin( q ), cos( q.yzx ) ) ).div( k.mul( 1.6 ) ).sub( U.infill.mul( U.cell ).mul( .16 ) ), full = d.toVar();
		If( U.shell.greaterThan( 0 ), () => { d.assign( max( full, full.add( U.shell ).negate() ) ); If( U.infill.greaterThan( 0 ), () => { d.assign( min( d, max( full, g ) ) ); } ); } ).ElseIf( U.infill.greaterThan( 0 ), () => { d.assign( max( full, g ) ); } );
		return d;

	} ).setLayout( { name: 'bodyField', type: 'float', inputs: [ { name: 'p', type: 'vec3' }, { name: 'f', type: 'float' } ] } );
	const at = p => body( p, sample( clamp( p, vec3( 0 ), S ) ).x );
	const isoColor = ( f, w ) => {

		const x = f.div( U.iso ), l = abs( fract( x.sub( .5 ) ).sub( .5 ) ).mul( U.iso ), line = smoothstep( w.mul( .6 ), w.mul( 1.6 ), l ), zero = smoothstep( w.mul( .8 ), w.mul( 1.7 ), abs( f ) ), t = clamp( abs( f ).div( U.iso.mul( 14 ) ), 0, 1 );
		const base = select( f.lessThan( 0 ), mix( vec3( .93, .62, .24 ), vec3( .42, .18, .05 ), t ), mix( vec3( .30, .52, .66 ), vec3( .07, .12, .17 ), t ) );
		return mix( vec3( .98 ), mix( base.mul( .55 ), base, line ), zero );

	};
	const color = Fn( () => {

		const ro = cameraPosition.add( S.mul( .5 ) ).toVar(), rd = normalize( positionWorld.sub( cameraPosition ) ).toVar();
		const inv = vec3( 1 ).div( select( abs( rd ).lessThan( vec3( 1e-7 ) ), vec3( 1e-7 ), rd ) ), a = ro.negate().mul( inv ), b = S.sub( ro ).mul( inv ), lo = min( a, b ), hi = max( a, b );
		const t = max( max( lo.x, lo.y, lo.z ), 0 ).toVar(), t1 = min( hi.x, hi.y, hi.z ).toVar(), over = vec4( 0 ).toVar(), out = vec4( 0 ).toVar(), hit = float( 0 ).toVar(), h = float( 1 ).toVar(), n = float( 0 ).toVar();
		// section plane: keep the side dot( p, n ) < c, and show the field on it
		const nd = dot( rd, U.cutN ), tp = U.cutC.sub( dot( ro, U.cutN ) ).div( select( abs( nd ).lessThan( 1e-6 ), 1e-6, nd ) ).toVar(), open = U.cutC.lessThan( 1e8 ), front = nd.lessThan( 0 );
		If( open.and( front ).and( tp.greaterThan( t ) ).and( tp.lessThan( t1 ) ), () => {

			const p = ro.add( rd.mul( tp ) ).toVar(), f = sample( p ).x.toVar(), w = tp.mul( U.pix ).div( max( abs( nd ), .15 ) ), g = body( p, f ).toVar(), c = isoColor( g, w );
			// solid: opaque cap. outside: translucent field. voids inside the part (shell, gyroid): stay open so the cut shows depth
			If( g.lessThan( 0 ), () => { out.assign( vec4( c, 1 ) ); hit.assign( 2 ); } ).ElseIf( f.greaterThan( U.offset ), () => { over.assign( vec4( c, .55 ) ); } );

		} );
		If( open, () => { If( front, () => { t.assign( max( t, tp ) ); } ).Else( () => { t1.assign( min( t1, tp ) ); } ); } );
		If( hit.equal( 0 ).and( t.lessThan( t1 ) ), () => {

			t.addAssign( U.pix.mul( t ).mul( .5 ) ); const last = float( 1e9 ).toVar(), tl = t.toVar();
			Loop( { start: int( 0 ), end: int( steps ), type: 'int', condition: '<' }, () => {

				const p = ro.add( rd.mul( t ) ).toVar(), s = sample( p ).toVar(), d = body( p, s.x ).toVar(); n.addAssign( 1 ); h.assign( s.y );
				If( d.lessThan( t.mul( U.pix ).mul( .25 ) ), () => {

					// overshot: secant between the last two samples
					If( d.lessThan( 0 ).and( last.lessThan( 1e8 ) ), () => { t.assign( tl.add( t.sub( tl ).mul( last.div( last.sub( d ) ) ) ) ); } );
					hit.assign( 1 ); Break();

				} );
				last.assign( d ); tl.assign( t ); t.addAssign( d.mul( .97 ) ); If( t.greaterThan( t1 ), () => { Break(); } );

			} );

		} );
		If( hit.equal( 1 ), () => {

			const p = ro.add( rd.mul( t ) ).toVar(), e = max( h.mul( .22 ), t.mul( U.pix ).mul( .7 ) ).toVar(), k = vec2( 1, - 1 );
			const N = normalize( k.xyy.mul( at( p.add( k.xyy.mul( e ) ) ) ).add( k.yyx.mul( at( p.add( k.yyx.mul( e ) ) ) ) ).add( k.yxy.mul( at( p.add( k.yxy.mul( e ) ) ) ) ).add( k.xxx.mul( at( p.add( k.xxx.mul( e ) ) ) ) ) ).toVar();
			If( U.mode.equal( 1 ), () => { out.assign( vec4( N.mul( .5 ).add( .5 ), 1 ) ); } ).ElseIf( U.mode.equal( 3 ), () => { const x = clamp( n.div( 90 ), 0, 1 ); out.assign( vec4( mix( vec3( .06, .10, .16 ), mix( vec3( .25, .55, .62 ), vec3( .98, .75, .35 ), smoothstep( .35, 1, x ) ), smoothstep( 0, .35, x ) ), 1 ) ); } ).Else( () => {

				const L = normalize( vec3( .45, - .6, .85 ) ), V = rd.negate(), unit = length( S ).mul( .012 ), occ = float( 0 ).toVar(), sca = float( 1 ).toVar();
				Loop( { start: int( 1 ), end: int( 5 ), type: 'int', condition: '<', name: 'j' }, ( { j } ) => { const r = unit.mul( float( j ) ); occ.addAssign( max( r.sub( at( p.add( N.mul( r ) ) ) ), 0 ).mul( sca ) ); sca.mulAssign( .6 ); } );
				const ao = clamp( float( 1 ).sub( occ.div( unit ).mul( .55 ) ), .15, 1 ), sh = float( 1 ).toVar(), s = unit.mul( .6 ).toVar(), q0 = p.add( N.mul( e.mul( 2 ) ) ).toVar();
				Loop( { start: int( 0 ), end: int( 28 ), type: 'int', condition: '<', name: 'm' }, () => { const q = q0.add( L.mul( s ) ), d = at( q ).add( length( q.sub( clamp( q, vec3( 0 ), S ) ) ) ).toVar(); sh.assign( min( sh, d.mul( 14 ).div( s ) ) ); s.addAssign( clamp( d, unit.mul( .4 ), unit.mul( 8 ) ) ); If( sh.lessThan( .01 ), () => { Break(); } ); } );
				const dif = max( dot( N, L ), 0 ).mul( clamp( sh, 0, 1 ) ), sky = N.z.mul( .5 ).add( .5 ), spec = pow( max( dot( reflect( rd, N ), L ), 0 ), 40 ).mul( .28 ).mul( clamp( sh, 0, 1 ) ), rim = pow( float( 1 ).sub( max( dot( N, V ), 0 ) ), 4 ).mul( .22 );
				const lv = clamp( log2( U.h0.div( h ) ), 0, 6 ).div( 6 ), base = select( U.mode.equal( 2 ), mix( mix( vec3( .07, .17, .28 ), vec3( .16, .42, .38 ), smoothstep( 0, .55, lv ) ), vec3( .80, .42, .10 ), smoothstep( .55, 1, lv ) ), vec3( .34, .37, .40 ) );
				out.assign( vec4( base.mul( dif.mul( 1.15 ).add( mix( vec3( .16, .15, .15 ), vec3( .38, .43, .5 ), sky ).mul( ao ) ) ).add( spec ).add( rim.mul( ao ) ), 1 ) );

			} );

		} );
		const o = vec4( mix( out.rgb.mul( out.a ), over.rgb, over.a ), max( out.a, over.a ) ).toVar();
		o.a.lessThan( .01 ).discard(); return vec4( mix( vec3( .012, .015, .018 ), o.rgb.div( max( o.a, .01 ) ), o.a ), 1 );

	} );
	const m = new THREE.MeshBasicNodeMaterial( { side: THREE.BackSide } ); m.colorNode = color(); return m;

}
