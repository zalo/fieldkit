// CPU twin of native/combine.h (the TSL twin is in sdf.js).
const isect2 = ( a, b, c ) => { const m = Math.max( a, b ), s = 1 - c * c; if ( s < 0.01 || m <= 0 || a <= b * c || b <= a * c ) return m; return Math.sqrt( ( a * a + b * b - 2 * a * b * c ) / s ); };
function isect3( a, b, d, c0, c1, c2 ) {

	const m = Math.max( isect2( a, b, c0 ), isect2( a, d, c1 ), isect2( b, d, c2 ) ); if ( Math.max( a, b, d ) <= 0 ) return m;
	const g = 1 + 2 * c0 * c1 * c2 - c0 * c0 - c1 * c1 - c2 * c2; if ( g < 0.01 ) return m;
	const x = a * ( 1 - c2 * c2 ) + b * ( c1 * c2 - c0 ) + d * ( c0 * c2 - c1 ), y = a * ( c1 * c2 - c0 ) + b * ( 1 - c1 * c1 ) + d * ( c0 * c1 - c2 ), z = a * ( c0 * c2 - c1 ) + b * ( c0 * c1 - c2 ) + d * ( 1 - c0 * c0 );
	return x > 0 && y > 0 && z > 0 ? Math.sqrt( Math.max( 0, ( a * x + b * y + d * z ) / g ) ) : m;

}
function mixed3( a, b, d, c0, c1, c2 ) { const o = Math.min( isect2( a, b, c0 ), isect2( a, d, c1 ) ); return o > 0 ? o : Math.max( a, - isect2( - b, - d, c2 ) ); }
export function combine( op, v0, v1, v2, c, o ) {

	if ( op === 0 ) return v0; if ( op === 7 ) return Math.max( v0, v1, v2 ); if ( op === 8 ) return Math.min( v0, v1, v2 );
	const s = op & 1 ? 1 : - 1, r = c[ o + 3 ], a = v0 * s + r, b = v1 * s + r, d = v2 * s + r;
	return s * ( ( op <= 2 ? isect2( a, b, c[ o ] ) : op <= 4 ? isect3( a, b, d, c[ o ], c[ o + 1 ], c[ o + 2 ] ) : mixed3( a, b, d, c[ o ], c[ o + 1 ], c[ o + 2 ] ) ) - r );

}
export function prim( P, i, x, y, z ) {

	i *= 12; const t = P[ i ]; x -= P[ i + 4 ]; y -= P[ i + 5 ]; z -= P[ i + 6 ]; const ax = P[ i + 8 ], ay = P[ i + 9 ], az = P[ i + 10 ], h = x * ax + y * ay + z * az; if ( t === 0 ) return h;
	const s = P[ i + 1 ], p1 = P[ i + 2 ], p2 = P[ i + 3 ]; if ( t === 3 ) return ( Math.sqrt( x * x + y * y + z * z ) - p1 ) * s;
	const e = Math.hypot( x - h * ax, y - h * ay, z - h * az ); if ( t === 1 ) return ( e - p1 ) * s; if ( t === 2 ) return ( ( e - p1 ) * Math.cos( p2 ) - h * Math.sin( p2 ) ) * s; return ( Math.hypot( e - p1, h ) - p2 ) * s;

}
