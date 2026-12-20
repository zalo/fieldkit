// .bsdf decoder. Mirrors python/cadsdf/container.py:read.
import { combine, prim } from './combine.js';
export const NONE = 0xffffffff, PRIM = 0x80000000;

const inflate = async ( b ) => new Uint8Array( await new Response( new Blob( [ b ] ).stream().pipeThrough( new DecompressionStream( 'deflate-raw' ) ) ).arrayBuffer() );
function unshuffle( b, size, Type ) { const n = b.length / size, o = new Uint8Array( b.length ); for ( let k = 0; k < size; k ++ ) for ( let i = 0; i < n; i ++ ) o[ i * size + k ] = b[ k * n + i ]; return new Type( o.buffer ); }

const CRC = Uint32Array.from( { length: 256 }, ( _, n ) => { for ( let k = 0; k < 8; k ++ ) n = n & 1 ? 0xedb88320 ^ n >>> 1 : n >>> 1; return n; } );
const crc32 = a => { let c = - 1; for ( let i = 0; i < a.length; i ++ ) c = CRC[ ( c ^ a[ i ] ) & 255 ] ^ c >>> 8; return ( c ^ - 1 ) >>> 0; };

// first channel of an 8-bit PNG, without a canvas
async function unpng( b, w, h ) {

	const dv = new DataView( b.buffer, b.byteOffset, b.byteLength ), ch = { 0: 1, 2: 3, 4: 2, 6: 4 }[ b[ 25 ] ], idat = []; if ( dv.getUint32( 16 ) !== w || dv.getUint32( 20 ) !== h || b[ 24 ] !== 8 || ! ch || b[ 28 ] ) throw new Error( 'unexpected PNG layout' );
	for ( let p = 8; p < b.length; ) { const n = dv.getUint32( p ); if ( dv.getUint32( p + 4 ) === 0x49444154 ) idat.push( b.subarray( p + 8, p + 8 + n ) ); p += n + 12; }
	const d = new Uint8Array( await new Response( new Blob( idat ).stream().pipeThrough( new DecompressionStream( 'deflate' ) ) ).arrayBuffer() ), S = w * ch, o = new Uint8Array( w * h ); let prev = new Uint8Array( S );
	for ( let y = 0; y < h; y ++ ) {

		const f = d[ y * ( S + 1 ) ], r = d.subarray( y * ( S + 1 ) + 1, ( y + 1 ) * ( S + 1 ) );
		if ( f ) for ( let x = 0; x < S; x ++ ) {

			const l = x < ch ? 0 : r[ x - ch ], u = prev[ x ], c = x < ch ? 0 : prev[ x - ch ]; let v = f === 1 ? l : f === 2 ? u : f === 3 ? l + u >> 1 : 0;
			if ( f === 4 ) { const q = l + u - c, i = Math.abs( q - l ), j = Math.abs( q - u ), k = Math.abs( q - c ); v = i <= j && i <= k ? l : j <= k ? u : c; } r[ x ] += v;

		}
		for ( let x = 0; x < w; x ++ ) o[ y * w + x ] = r[ x * ch ]; prev = r;

	}
	return o;

}

let nativeJxl, wasm, altered = false;
// 8-bit grayscale lossless JXL -> Uint8Array. The browser's decoder is only trusted when the pixels match the checksum: colour management or
// canvas anti-fingerprinting can change values by one, which in a high byte moves a distance by 256 steps. jxl-oxide (WASM) otherwise.
async function decodeGray( bytes, w, h, crc, force ) {

	if ( nativeJxl !== false && force !== 'wasm' && crc !== undefined ) {

		const bmp = await createImageBitmap( new Blob( [ bytes ], { type: 'image/jxl' } ), { colorSpaceConversion: 'none', premultiplyAlpha: 'none' } ).catch( () => null );
		if ( bmp ) {

			const cx = new OffscreenCanvas( w, h ).getContext( '2d', { willReadFrequently: true } ); cx.drawImage( bmp, 0, 0 ); bmp.close();
			const d = cx.getImageData( 0, 0, w, h ).data, o = new Uint8Array( w * h ); for ( let i = 0; i < o.length; i ++ ) o[ i ] = d[ 4 * i ]; if ( crc32( o ) === crc ) return { o, via: 'native' }; altered = true;

		}
		nativeJxl = false;

	}
	wasm ??= import( 'jxl-oxide-wasm' ).then( async m => { await m.default(); return m; } );
	const im = new ( await wasm ).JxlImage(); im.feedBytes( bytes ); im.tryInit(); const png = im.render().encodeToPng(); im.free(); // encodeToPng frees the render
	const o = await unpng( png, w, h ); if ( crc !== undefined && crc32( o ) !== crc ) throw new Error( 'brick image failed its checksum' );
	return { o, via: altered ? 'WASM, browser decoder not exact' : 'WASM' };

}

// node arrays + brick samples -> the buffers and atlas SDFMap uploads
export function pack( { H, N, level, I, J, K, op, ref, cs, prims, vox, nv, at, lin } ) {

	// finest-level index and GPU-ready node records
	const F = H.levels, nb = H.nb, isVox = r => r < PRIM, idx = at[ F ]; for ( let k = 0; k < nb[ 2 ] << F; k ++ ) for ( let j = 0; j < nb[ 1 ] << F; j ++ ) for ( let i = 0; i < nb[ 0 ] << F; i ++ ) { const a = lin( F, i, j, k ); for ( let s = 1; idx[ a ] < 0; s ++ ) idx[ a ] = at[ F - s ][ lin( F - s, i >> s, j >> s, k >> s ) ]; }
	const nodesU = new Uint32Array( 8 * N ); for ( let n = 0; n < N; n ++ ) nodesU.set( [ I[ n ] | J[ n ] << 10 | K[ n ] << 20, level[ n ] | op[ n ] << 8, ref[ 3 * n ], ref[ 3 * n + 1 ], ref[ 3 * n + 2 ], 0, 0, 0 ], 8 * n );
	const voxLevel = new Uint8Array( nv ); for ( let n = 0; n < N; n ++ ) for ( let a = 0; a < 3; a ++ ) if ( isVox( ref[ 3 * n + a ] ) ) voxLevel[ ref[ 3 * n + a ] ] = level[ n ];
	// atlas: 9^3 bricks, half floats in units of the brick's cell size (most precise at the surface)
	const ax = Math.max( 1, Math.min( 200, Math.ceil( Math.cbrt( nv ) ) ) ), ay = Math.max( 1, Math.min( 200, Math.ceil( nv / ax / ax ) ) ), az = Math.max( 1, Math.ceil( nv / ax / ay ) ), AX = ax * 9, AY = ay * 9, half = new Float16Array( AX * AY * az * 9 );
	for ( let v = 0; v < nv; v ++ ) { const s = ( 1 << voxLevel[ v ] ) / H.h0, bx = v % ax, by = Math.floor( v / ax ) % ay, bz = Math.floor( v / ax / ay ); let o = v * 729; for ( let z = 0; z < 9; z ++ ) for ( let y = 0; y < 9; y ++ ) { let t = ( ( bz * 9 + z ) * AY + by * 9 + y ) * AX + bx * 9; for ( let x = 0; x < 9; x ++ ) half[ t ++ ] = vox[ o ++ ] * s; } }
	return { header: H, index: new Uint32Array( idx.buffer ), nodesU, nodesF: cs, prims, atlas: new Uint16Array( half.buffer ), atlasSize: [ AX, AY, az * 9 ], bricksPerRow: [ ax, ay, az ], voxCount: nv };

}

export async function decodeBSDF( buf, { force } = {} ) {

	const t0 = performance.now(), dv = new DataView( buf ); if ( dv.getUint32( 0, false ) !== 0x42534446 ) throw new Error( 'not a .bsdf file' );
	const hl = dv.getUint32( 8, true ), H = JSON.parse( new TextDecoder().decode( new Uint8Array( buf, 12, hl ) ) ), sec = k => new Uint8Array( buf, 12 + hl + H.sections[ k ][ 0 ], H.sections[ k ][ 1 ] ), T = {};
	await Promise.all( [ 'mask', 'op', 'kind', 'cr', 'prims', 'exp', 'qplane', 'ri', 'qi' ].map( async k => { T[ k ] = await inflate( sec( k ) ); } ) );
	const img = {}, t1 = performance.now(); let via = 'native';
	await Promise.all( [ 'R', 'Q' ].filter( k => H[ k ] ).flatMap( k => [ 'lo', 'hi' ].map( async x => { const r = await decodeGray( sec( k + x ), H.img[ k ][ 1 ], H.img[ k ][ 0 ], H.crc?.[ k + x ], force ); img[ k + x ] = r.o; if ( r.via !== 'native' ) via = r.via; } ) ) );
	const t2 = performance.now(), N = H.nodes, L = H.levels, nb = H.nb, op = T.op, kind = unshuffle( T.kind, 2, Uint16Array ), cr = unshuffle( T.cr, 4, Float32Array ), pr = unshuffle( T.prims, 4, Float32Array ), nP = H.prims, prims = new Float32Array( nP * 12 );
	for ( let i = 0; i < nP; i ++ ) for ( let k = 0; k < 12; k ++ ) prims[ i * 12 + k ] = pr[ k * nP + i ];
	// octree: breadth-first, one child mask per node
	const level = new Uint8Array( N ), I = new Uint16Array( N ), J = new Uint16Array( N ), K = new Uint16Array( N ), parent = new Int32Array( N ).fill( - 1 ), oct = new Uint8Array( N ); let c = nb[ 0 ] * nb[ 1 ] * nb[ 2 ];
	for ( let i = 0; i < c; i ++ ) { I[ i ] = i % nb[ 0 ]; J[ i ] = Math.floor( i / nb[ 0 ] ) % nb[ 1 ]; K[ i ] = Math.floor( i / nb[ 0 ] / nb[ 1 ] ); }
	for ( let p = 0; p < N; p ++ ) for ( let o = 0; o < 8; o ++ ) if ( T.mask[ p ] >> o & 1 ) { level[ c ] = level[ p ] + 1; parent[ c ] = p; oct[ c ] = o; I[ c ] = 2 * I[ p ] + ( o & 1 ); J[ c ] = 2 * J[ p ] + ( o >> 1 & 1 ); K[ c ] = 2 * K[ p ] + ( o >> 2 ); c ++; }
	const at = []; for ( let l = 0; l <= L; l ++ ) at.push( new Int32Array( ( nb[ 0 ] * nb[ 1 ] * nb[ 2 ] ) << 3 * l ).fill( - 1 ) );
	const lin = ( l, i, j, k ) => ( k * ( nb[ 1 ] << l ) + j ) * ( nb[ 0 ] << l ) + i; for ( let n = 0; n < N; n ++ ) at[ level[ n ] ][ lin( level[ n ], I[ n ], J[ n ], K[ n ] ) ] = n;
	// channel references, combine constants
	const ref = new Uint32Array( 3 * N ).fill( NONE ), cs = new Float32Array( 4 * N ), whole = new Uint8Array( N ); let nv = 0, f = 0; const nf = cr.length / 4;
	for ( let n = 0; n < N; n ++ ) {

		for ( let a = 0; a < 3; a ++ ) { const k = kind[ a * N + n ]; if ( k !== 0xffff ) ref[ 3 * n + a ] = k === 0xfffe ? nv ++ : ( PRIM | k ) >>> 0; }
		if ( op[ n ] ) { for ( let k = 0; k < 4; k ++ ) cs[ 4 * n + k ] = cr[ k * nf + f ]; f ++; }
		const l = level[ n ]; whole[ n ] = l === 0 || I[ n ] + 1 === nb[ 0 ] << l || J[ n ] + 1 === nb[ 1 ] << l || K[ n ] + 1 === nb[ 2 ] << l ? 1 : 0;

	}
	const vox = new Float32Array( nv * 729 ), q = H.q, isVox = r => r < PRIM;
	const pix = ( k, b, tw, th, x, y ) => { const W = H.img[ k ][ 1 ], cols = Math.floor( W / tw ), i = ( Math.floor( b / cols ) * th + y ) * W + ( b % cols ) * tw + x; return img[ k + 'lo' ][ i ] + ( img[ k + 'hi' ][ i ] - 128 ) * 256 - 128; };
	const back = b => { const d = unshuffle( b, 4, Int32Array ); let s = - 1; for ( let i = 0; i < d.length; i ++ ) d[ i ] = s += d[ i ]; return d; }, Ri = back( T.ri ), Qi = back( T.qi );
	// bricks coded against a plane
	const qp = unshuffle( T.qplane, 4, Int32Array ), nQ = qp.length / 4; let qn = 0;
	for ( let n = 0; n < N; n ++ ) if ( op[ n ] || whole[ n ] ) for ( let a = 0; a < 3; a ++ ) {

		const r = ref[ 3 * n + a ]; if ( ! isVox( r ) ) continue; const b = Qi[ qn ], s = q / 4, A = qp[ qn ] * s, B = qp[ nQ + qn ] * s, C = qp[ 2 * nQ + qn ] * s, D = qp[ 3 * nQ + qn ] * s; qn ++; let o = r * 729;
		for ( let z = 0; z < 9; z ++ ) for ( let y = 0; y < 9; y ++ ) for ( let x = 0; x < 9; x ++ ) vox[ o ++ ] = A * ( x - 4 ) + B * ( y - 4 ) + C * ( z - 4 ) + D + pix( 'Q', b, 27, 27, ( z % 3 ) * 9 + x, Math.floor( z / 3 ) * 9 + y ) * q;

	}
	const tri = ( o, x, y, z ) => { const i = Math.min( 7, Math.max( 0, x | 0 ) ), j = Math.min( 7, Math.max( 0, y | 0 ) ), k = Math.min( 7, Math.max( 0, z | 0 ) ); x -= i; y -= j; z -= k; o = o * 729 + k * 81 + j * 9 + i; const l = ( a, b, t ) => a + ( b - a ) * t; return l( l( l( vox[ o ], vox[ o + 1 ], x ), l( vox[ o + 9 ], vox[ o + 10 ], x ), y ), l( l( vox[ o + 81 ], vox[ o + 82 ], x ), l( vox[ o + 90 ], vox[ o + 91 ], x ), y ), z ); };
	const evalNode = ( n, x, y, z ) => { const h = H.h0 / ( 1 << level[ n ] ), v = [ 0, 0, 0 ]; for ( let a = 0; a < 3; a ++ ) { const r = ref[ 3 * n + a ]; v[ a ] = r === NONE ? v[ 0 ] : isVox( r ) ? tri( r, x / h - 8 * I[ n ], y / h - 8 * J[ n ], z / h - 8 * K[ n ] ) : prim( prims, r - PRIM, x, y, z ); } return combine( op[ n ], v[ 0 ], v[ 1 ], v[ 2 ], cs, 4 * n ); };
	// bricks coded against their parent, level by level
	const plain = [], byLevel = Array.from( { length: L + 1 }, () => [] ); for ( let n = 0; n < N; n ++ ) if ( ! op[ n ] && ! whole[ n ] && isVox( ref[ 3 * n ] ) ) { byLevel[ level[ n ] ].push( n, plain.length ); plain.push( n ); }
	const t3 = performance.now(), rng = [ [ 0, 1 ], [ 0, 9 ], [ 8, 9 ] ];
	for ( let l = 1; l <= L; l ++ ) {

		const list = byLevel[ l ], h = H.h0 / ( 1 << l ), X = nb[ 0 ] << l, Y = nb[ 1 ] << l, Z = nb[ 2 ] << l;
		for ( let m = 0; m < list.length; m += 2 ) {

			const n = list[ m ], pi = list[ m + 1 ], O = ref[ 3 * n ] * 729, P = ref[ 3 * parent[ n ] ] * 729, o = oct[ n ], ox = ( o & 1 ) * 4, oy = ( o >> 1 & 1 ) * 4, oz = ( o >> 2 ) * 4, st = q * ( 1 << T.exp[ pi ] ), b = Ri[ pi ];
			for ( let z = 0; z < 9; z ++ ) for ( let y = 0; y < 9; y ++ ) for ( let x = 0; x < 9; x ++ ) {

				const a = P + ( oz + ( z >> 1 ) ) * 81 + ( oy + ( y >> 1 ) ) * 9 + ox + ( x >> 1 ), dx = x & 1, dy = ( y & 1 ) * 9, dz = ( z & 1 ) * 81;
				let v = .125 * ( vox[ a ] + vox[ a + dx ] + vox[ a + dy ] + vox[ a + dx + dy ] + vox[ a + dz ] + vox[ a + dx + dz ] + vox[ a + dy + dz ] + vox[ a + dx + dy + dz ] );
				if ( x < 8 && y < 8 && z < 8 ) v += pix( 'R', b, 32, 16, ( z & 3 ) * 8 + x, ( z >> 2 ) * 8 + y ) * st; vox[ O + z * 81 + y * 9 + x ] = v;

			}
			// samples shared with a coarser feature brick take that brick's value
			for ( let d = 0; d < 27; d ++ ) {

				if ( d === 13 ) continue; const dx = d % 3 - 1, dy = Math.floor( d / 3 ) % 3 - 1, dz = Math.floor( d / 9 ) - 1, i = I[ n ] + dx, j = J[ n ] + dy, k = K[ n ] + dz; if ( i < 0 || j < 0 || k < 0 || i >= X || j >= Y || k >= Z || at[ l ][ lin( l, i, j, k ) ] >= 0 ) continue;
				let g = - 1; for ( let s = 1; s <= l && g < 0; s ++ ) g = at[ l - s ][ lin( l - s, i >> s, j >> s, k >> s ) ]; if ( ! op[ g ] ) continue;
				const [ x0, x1 ] = rng[ dx + 1 ], [ y0, y1 ] = rng[ dy + 1 ], [ z0, z1 ] = rng[ dz + 1 ]; for ( let z = z0; z < z1; z ++ ) for ( let y = y0; y < y1; y ++ ) for ( let x = x0; x < x1; x ++ ) vox[ O + z * 81 + y * 9 + x ] = evalNode( g, ( 8 * I[ n ] + x ) * h, ( 8 * J[ n ] + y ) * h, ( 8 * K[ n ] + z ) * h );

			}

		}
		// far faces come from same-level neighbours
		for ( let m = 0; m < list.length; m += 2 ) { const n = list[ m ], O = ref[ 3 * n ] * 729; for ( const d of [ 1, 2, 4, 6, 5, 3, 7 ] ) {

			const dx = d & 1, dy = d >> 1 & 1, dz = d >> 2, g = at[ l ][ lin( l, I[ n ] + dx, J[ n ] + dy, K[ n ] + dz ) ]; if ( g < 0 ) continue; const vx = ! op[ g ] && isVox( ref[ 3 * g ] ), G = ref[ 3 * g ] * 729;
			for ( let z = dz * 8; z < 8 + dz; z ++ ) for ( let y = dy * 8; y < 8 + dy; y ++ ) for ( let x = dx * 8; x < 8 + dx; x ++ ) vox[ O + z * 81 + y * 9 + x ] = vx ? vox[ G + ( z & 7 ) * 81 + ( y & 7 ) * 9 + ( x & 7 ) ] : evalNode( g, ( 8 * I[ n ] + x ) * h, ( 8 * J[ n ] + y ) * h, ( 8 * K[ n ] + z ) * h );

		} }

	}
	const out = pack( { H, N, level, I, J, K, op, ref, cs, prims, vox, nv, at, lin } );
	const t4 = performance.now();
	return { ...out, via, times: { tables: t1 - t0, jxl: t2 - t1, reconstruct: t4 - t2, total: t4 - t0 } };

}
