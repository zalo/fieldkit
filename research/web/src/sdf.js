// TSL evaluation of a .bsdf brickmap: O(1) lookup, 1-3 channels, combine rule. Twin of native/combine.h.
import * as THREE from 'three/webgpu';
import { Fn, If, abs, bool, clamp, cos, dot, float, floor, int, ivec3, length, max, min, select, sin, sqrt, storage, texture3D, uint, uvec3, uvec4, vec2, vec3, vec4 } from 'three/tsl';

const isect2 = Fn( ( [ a, b, c ] ) => {

	const m = max( a, b ), s = c.mul( c ).oneMinus(), e = sqrt( max( a.mul( a ).add( b.mul( b ) ).sub( a.mul( b ).mul( c ).mul( 2 ) ), 0 ).div( max( s, 0.01 ) ) );
	return select( s.lessThan( 0.01 ).or( m.lessThanEqual( 0 ) ).or( a.lessThanEqual( b.mul( c ) ) ).or( b.lessThanEqual( a.mul( c ) ) ), m, e );

} ).setLayout( { name: 'isect2', type: 'float', inputs: [ { name: 'a', type: 'float' }, { name: 'b', type: 'float' }, { name: 'c', type: 'float' } ] } );

const isect3 = Fn( ( [ v, c ] ) => {

	const a = v.x, b = v.y, d = v.z, m = max( isect2( a, b, c.x ), isect2( a, d, c.y ), isect2( b, d, c.z ) ).toVar();
	const g = c.x.mul( c.y ).mul( c.z ).mul( 2 ).add( 1 ).sub( dot( c, c ) );
	If( max( a, b, d ).greaterThan( 0 ).and( g.greaterThanEqual( 0.01 ) ), () => {

		const x = a.mul( c.z.mul( c.z ).oneMinus() ).add( b.mul( c.y.mul( c.z ).sub( c.x ) ) ).add( d.mul( c.x.mul( c.z ).sub( c.y ) ) );
		const y = a.mul( c.y.mul( c.z ).sub( c.x ) ).add( b.mul( c.y.mul( c.y ).oneMinus() ) ).add( d.mul( c.x.mul( c.y ).sub( c.z ) ) );
		const z = a.mul( c.x.mul( c.z ).sub( c.y ) ).add( b.mul( c.x.mul( c.y ).sub( c.z ) ) ).add( d.mul( c.x.mul( c.x ).oneMinus() ) );
		If( min( x, y, z ).greaterThan( 0 ), () => { m.assign( sqrt( max( a.mul( x ).add( b.mul( y ) ).add( d.mul( z ) ).div( g ), 0 ) ) ); } );

	} );
	return m;

} ).setLayout( { name: 'isect3', type: 'float', inputs: [ { name: 'v', type: 'vec3' }, { name: 'c', type: 'vec3' } ] } );

const mixed3 = Fn( ( [ v, c ] ) => {

	const o = min( isect2( v.x, v.y, c.x ), isect2( v.x, v.z, c.y ) );
	return select( o.greaterThan( 0 ), o, max( v.x, isect2( v.y.negate(), v.z.negate(), c.z ).negate() ) );

} ).setLayout( { name: 'mixed3', type: 'float', inputs: [ { name: 'v', type: 'vec3' }, { name: 'c', type: 'vec3' } ] } );

const combine = Fn( ( [ op, v, c ] ) => {

	const r = v.x.toVar();
	If( op.equal( 7 ), () => { r.assign( max( v.x, v.y, v.z ) ); } ).ElseIf( op.equal( 8 ), () => { r.assign( min( v.x, v.y, v.z ) ); } ).ElseIf( op.greaterThan( 0 ), () => {

		const s = select( op.bitAnd( 1 ).equal( 1 ), float( 1 ), float( - 1 ) ), w = v.mul( s ).add( c.w ).toVar();
		If( op.lessThanEqual( 2 ), () => { r.assign( isect2( w.x, w.y, c.x ) ); } ).ElseIf( op.lessThanEqual( 4 ), () => { r.assign( isect3( w, c.xyz ) ); } ).Else( () => { r.assign( mixed3( w, c.xyz ) ); } );
		r.assign( r.sub( c.w ).mul( s ) );

	} );
	return r;

} ).setLayout( { name: 'combineChannels', type: 'float', inputs: [ { name: 'op', type: 'uint' }, { name: 'v', type: 'vec3' }, { name: 'c', type: 'vec4' } ] } );

const ro = ( array, size, type ) => storage( new THREE.StorageBufferAttribute( array, size ), type, array.length / size ).toReadOnly();

export class SDFMap {

	constructor( d ) {

		const H = d.header; this.data = d; this.header = H; this.dims = H.nb.map( n => n << H.levels ); this.brick = 8 * H.h0 / ( 1 << H.levels ); this.h = this.brick / 8; this.size = new THREE.Vector3( ...H.nb ).multiplyScalar( 8 * H.h0 ); this.origin = new THREE.Vector3( ...H.org );
		const tex = this.atlas = new THREE.Data3DTexture( d.atlas, ...d.atlasSize ); tex.format = THREE.RedFormat; tex.type = THREE.HalfFloatType; tex.minFilter = tex.magFilter = THREE.LinearFilter; tex.unpackAlignment = 2; tex.needsUpdate = true;
		this.index = ro( d.index, 1, 'uint' ); this.nodesU = ro( d.nodesU, 4, 'uvec4' ); this.nodesF = ro( d.nodesF, 4, 'vec4' ); this.prims = ro( d.prims, 4, 'vec4' );
		this.gpuBytes = d.index.byteLength + d.nodesU.byteLength + d.nodesF.byteLength + d.prims.byteLength + d.atlas.byteLength;
	}

	// TSL functions of this map. Call once per material / compute node: three.js caches the code of Fn nodes with a layout
	// without registering their buffers again, so sharing them between two pipelines breaks the second one.
	fns() {

		const d = this.data, H = this.header, tex = this.atlas, [ ax, ay ] = d.bricksPerRow, inv = new THREE.Vector3( ...d.atlasSize.map( x => 1 / x ) ), id = H.name.replace( /\W/g, '' ).slice( 0, 20 ) + ( SDFMap.uid = ( SDFMap.uid || 0 ) + 1 );
		// one channel: atlas brick or closed-form primitive. p: position from the map origin, u: brick coordinates 0..8, h: cell size
		const channel = Fn( ( [ slot, p, u, h ] ) => {

			const r = float( 0 ).toVar();
			If( slot.lessThan( uint( 0x80000000 ) ), () => {

				const b = uvec3( slot.mod( ax ), slot.div( ax ).mod( ay ), slot.div( ax * ay ) );
				r.assign( texture3D( tex, vec3( b ).mul( 9 ).add( 0.5 ).add( u ).mul( vec3( inv.x, inv.y, inv.z ) ) ).level( int( 0 ) ).x.mul( h ) );

			} ).Else( () => {

				const i = slot.bitAnd( 0x7fffffff ).mul( 3 ), q = this.prims.element( i ).toVar(), w = p.sub( this.prims.element( i.add( 1 ) ).xyz ).toVar(), a = this.prims.element( i.add( 2 ) ).xyz.toVar(), z = dot( w, a ).toVar();
				If( q.x.equal( 0 ), () => { r.assign( z ); } ).ElseIf( q.x.equal( 3 ), () => { r.assign( length( w ).sub( q.z ).mul( q.y ) ); } ).Else( () => {

					const e = length( w.sub( a.mul( z ) ) ).sub( q.z ).toVar();
					If( q.x.equal( 1 ), () => { r.assign( e.mul( q.y ) ); } ).ElseIf( q.x.equal( 2 ), () => { r.assign( e.mul( cos( q.w ) ).sub( z.mul( sin( q.w ) ) ).mul( q.y ) ); } ).Else( () => { r.assign( length( vec2( e, z ) ).sub( q.w ).mul( q.y ) ); } );

				} );

			} );
			return r;

		} ).setLayout( { name: 'channel' + id, type: 'float', inputs: [ { name: 'slot', type: 'uint' }, { name: 'p', type: 'vec3' }, { name: 'u', type: 'vec3' }, { name: 'h', type: 'float' } ] } );

		// p: position from the map origin, inside the domain. Returns ( distance, cell size of the brick used )
		const sample = Fn( ( [ p ] ) => {

			const c = uvec3( clamp( floor( p.div( this.brick ) ), vec3( 0 ), vec3( this.dims[ 0 ] - 1, this.dims[ 1 ] - 1, this.dims[ 2 ] - 1 ) ) );
			const n = this.index.element( c.z.mul( this.dims[ 1 ] ).add( c.y ).mul( this.dims[ 0 ] ).add( c.x ) ).toVar(), A = this.nodesU.element( n.mul( 2 ) ).toVar();
			const h = float( H.h0 ).div( float( uint( 1 ).shiftLeft( A.y.bitAnd( 255 ) ) ) ).toVar(), op = A.y.shiftRight( 8 ).toVar();
			const u = clamp( p.div( h ).sub( vec3( uvec3( A.x.bitAnd( 1023 ), A.x.shiftRight( 10 ).bitAnd( 1023 ), A.x.shiftRight( 20 ).bitAnd( 1023 ) ).mul( 8 ) ) ), 0, 8 ).toVar(), v = vec3( channel( A.z, p, u, h ) ).toVar();
			If( op.greaterThan( 0 ), () => {

				v.y.assign( channel( A.w, p, u, h ) ); const r2 = this.nodesU.element( n.mul( 2 ).add( 1 ) ).x.toVar(); If( r2.notEqual( uint( 0xffffffff ) ), () => { v.z.assign( channel( r2, p, u, h ) ); } );
				v.x.assign( combine( op, v, this.nodesF.element( n ) ) );

			} );
			return vec2( v.x, h );

		} ).setLayout( { name: 'sdf' + id, type: 'vec2', inputs: [ { name: 'p', type: 'vec3' } ] } );
		// anywhere in space: outside the domain, add the distance to it
		const distance = p => { const q = clamp( p, vec3( 0 ), vec3( this.size.x, this.size.y, this.size.z ) ).toVar(); return sample( q ).x.add( length( p.sub( q ) ) ); };
		return { sample, distance };

	}

	dispose() { this.atlas.dispose(); }

}
