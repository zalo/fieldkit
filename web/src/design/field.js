// Places the picture of a FieldView (js/gpu.js) in a three.js scene: a full-screen TSL material with the right depth, so that other objects mix with it.
import * as THREE from 'three/webgpu'
import { ivec2, positionGeometry, screenUV, texture, textureLoad, uniform, vec2, vec4 } from 'three/tsl'
import { FieldView } from '../../../js/gpu.js'

const phone = matchMedia('(pointer: coarse)').matches, wrap = (t, type, format, filter) => Object.assign(new THREE.ExternalTexture(t), { type, format, minFilter: filter, magFilter: filter, generateMipmaps: false, needsUpdate: true })
export class FieldLayer {
  constructor(renderer, scene) { Object.assign(this, { renderer, scene, device: renderer.backend.device, view: null, mesh: null, shown: uniform(new THREE.Vector2(1, 1)), size: uniform(new THREE.Vector2(1, 1)), m: new THREE.Matrix4(), i: new THREE.Matrix4(), v: [0, 1, 2].map(() => new THREE.Vector3()), token: 0 }) }
  /** d: the result of Body.view. Resolves to false when another design was opened in the meantime. */
  async load(d) { const k = ++this.token, view = await FieldView.create(this.device, d.shape, phone ? { detail: 96, memory: 40 << 20 } : {}); if (k !== this.token) { view.destroy(); return false } this.view?.destroy(); this.view = view; this.fit(d); this.resize(); return true }
  fit({ lo, hi, reach }) { this.view.setDomain(lo, hi, reach) }
  close() { this.token++; this.view?.destroy(); this.view = null; this.hide(false) }
  hide(on) { if (this.mesh) this.mesh.visible = on }
  resize() {
    const s = this.renderer.getDrawingBufferSize(new THREE.Vector2()), V = this.view; if (!V || !s.x) return; if (V.W === s.x && V.H === s.y && this.of === V) return; V.resize(s.x, s.y); this.of = V; this.size.value.copy(s); const c = wrap(V.color, THREE.HalfFloatType, THREE.RGBAFormat, THREE.LinearFilter), z = wrap(V.depth, THREE.FloatType, THREE.RedFormat, THREE.NearestFilter)
    if (!this.mesh) {
      const q = screenUV.mul(this.shown), at = q.min(this.shown.sub(vec2(.5).div(this.size))), m = new THREE.NodeMaterial(), back = this.scene.background; this.c = texture(c, at); this.z = textureLoad(z, ivec2(q.mul(this.size))); m.vertexNode = vec4(positionGeometry.xy, 0, 1); m.fragmentNode = vec4(this.c.rgb.add(uniform(back).mul(this.c.a.oneMinus())), 1); m.depthNode = this.z.r; m.depthWrite = true; m.toneMapped = false
      const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute([-1, -1, 0, 3, -1, 0, -1, 3, 0], 3)); this.mesh = new THREE.Mesh(g, m); this.mesh.frustumCulled = false; this.mesh.renderOrder = -1; this.scene.add(this.mesh)
    } else { this.c.value.dispose(); this.z.value.dispose(); this.c.value = c; this.z.value = z }
  }
  /** Computes one frame; false when the GPU has not finished the ones before. */
  frame(camera, moving, plane, iso) {
    const [r, u, b] = this.v; camera.matrixWorld.extractBasis(r, u, b); this.m.multiplyMatrices(camera.projectionMatrix, camera.matrixWorldInverse); this.i.copy(this.m).invert(); const p = camera.isPerspectiveCamera
    if (!this.view.frame({ matrix: this.m.elements, inverse: this.i.elements, right: r.toArray(), up: u.toArray(), back: b.toArray(), slope: p ? Math.tan(THREE.MathUtils.degToRad(camera.fov / 2)) : 0, flat: p ? 0 : camera.top / camera.zoom, plane, iso }, moving)) return false
    this.shown.value.set(...this.view.shown); return true
  }
}
