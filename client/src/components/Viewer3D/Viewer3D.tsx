import { useCallback, useEffect, useMemo, useRef, useState } from 'react'
import type { ChangeEvent, PointerEvent as ReactPointerEvent, ReactNode } from 'react'
import katex from 'katex'
import Tex from '../Tex/Tex.tsx'
import './Viewer3D.css'

const FOG_LEVELS = 6

export interface ViewerData {
  n: number
  positions: number[]
  contacts: number[]
}

type ColorMode = 'depth' | 'contacts' | 'order' | 'radius'

const SEQ = [
  '#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#257de0',
  '#2370cd', '#1b64be', '#1757ac', '#0f4a96',
]

const DEPTH_COLOUR = '#257de0'

const A0_HTML = katex.renderToString('a_0', { throwOnError: false })

const BACKGROUND: [number, number, number] = [255, 255, 255]

type Mat3 = number[]

interface Geometry {
  x: Float32Array
  y: Float32Array
  z: Float32Array
  rad: Float32Array
  rmax: number
  cmin: number
  cmax: number
}

interface Frame {
  sx: Float32Array
  sy: Float32Array
  sz: Float32Array
  order: Uint32Array
  drawn: number
  scale: number
}

interface View {
  r: Mat3
  zoom: number
  panX: number
  panY: number
}

const IDENTITY: Mat3 = [1, 0, 0, 0, 1, 0, 0, 0, 1]

function mul(a: Mat3, b: Mat3): Mat3 {
  const out = new Array<number>(9)
  for (let i = 0; i < 3; i++) {
    for (let j = 0; j < 3; j++) {
      out[3 * i + j] = a[3 * i] * b[j] + a[3 * i + 1] * b[3 + j] + a[3 * i + 2] * b[6 + j]
    }
  }
  return out
}

function rotate(r: Mat3, ax: number, ay: number): Mat3 {
  const cy = Math.cos(ax), sy = Math.sin(ax)
  const cx = Math.cos(ay), sx = Math.sin(ay)
  const ry: Mat3 = [cy, 0, sy, 0, 1, 0, -sy, 0, cy]
  const rx: Mat3 = [1, 0, 0, 0, cx, -sx, 0, sx, cx]
  return mul(rx, mul(ry, r))
}

function initialView(): View {
  return { r: rotate(IDENTITY, 0.6, -0.4), zoom: 1, panX: 0, panY: 0 }
}

function buildGeometry(a: ViewerData): Geometry {
  const n = a.n
  const p = a.positions
  let cx = 0, cy = 0, cz = 0
  for (let i = 0; i < n; i++) {
    cx += p[3 * i]
    cy += p[3 * i + 1]
    cz += p[3 * i + 2]
  }
  cx /= n
  cy /= n
  cz /= n

  const x = new Float32Array(n)
  const y = new Float32Array(n)
  const z = new Float32Array(n)
  const rad = new Float32Array(n)
  let rmax = 0
  let cmin = Infinity
  let cmax = 0
  for (let i = 0; i < n; i++) {
    x[i] = p[3 * i] - cx
    y[i] = p[3 * i + 1] - cy
    z[i] = p[3 * i + 2] - cz
    rad[i] = Math.hypot(x[i], y[i], z[i])
    rmax = Math.max(rmax, rad[i])
    cmin = Math.min(cmin, a.contacts[i])
    cmax = Math.max(cmax, a.contacts[i])
  }
  return { x, y, z, rad, rmax: rmax + 1, cmin, cmax }
}

function hexToRgb(hex: string): [number, number, number] {
  const v = parseInt(hex.replace('#', ''), 16)
  return [(v >> 16) & 255, (v >> 8) & 255, v & 255]
}

function makeSprite(color: string, fog: number, px: number) {
  const size = Math.max(2, Math.ceil(px))
  const canvas = document.createElement('canvas')
  canvas.width = size
  canvas.height = size
  const g = canvas.getContext('2d')
  if (!g) return canvas

  const rgb = hexToRgb(color)
  const t = (fog / (FOG_LEVELS - 1)) * 0.65
  const mix = (k: number) => rgb.map((v, i) => Math.round(v * k * (1 - t) + BACKGROUND[i] * t))
  const mid = mix(1.0)
  const hi = mid.map((v) => Math.min(255, v + 70))
  const lo = mix(0.55)

  const gradient = g.createRadialGradient(size * 0.36, size * 0.33, size * 0.04, size * 0.5, size * 0.5, size * 0.5)
  gradient.addColorStop(0, `rgb(${hi.join(',')})`)
  gradient.addColorStop(0.45, `rgb(${mid.join(',')})`)
  gradient.addColorStop(1, `rgb(${lo.join(',')})`)
  g.fillStyle = gradient
  g.beginPath()
  g.arc(size / 2, size / 2, size / 2 - 0.25, 0, 2 * Math.PI)
  g.fill()
  return canvas
}

function colorStep(i: number, mode: ColorMode, geom: Geometry, contacts: number[], n: number, steps: number) {
  let t = 0
  if (mode === 'contacts') t = (contacts[i] - geom.cmin) / Math.max(1, geom.cmax - geom.cmin)
  else if (mode === 'order') t = i / Math.max(1, n - 1)
  else if (mode === 'radius') t = geom.rad[i] / geom.rmax
  return Math.max(0, Math.min(steps - 1, Math.round(t * (steps - 1))))
}

const SPEED_STEPS = 1000

function speedFromSlider(v: number, n: number) {
  return 10 ** ((v / SPEED_STEPS) * Math.log10(Math.max(n, 10)))
}

function sliderFromSpeed(rate: number, n: number) {
  return Math.round((Math.log10(rate) / Math.log10(Math.max(n, 10))) * SPEED_STEPS)
}

function formatSpeed(rate: number) {
  return rate < 10 ? rate.toFixed(1) : Math.round(rate).toLocaleString()
}

interface Props {
  data: ViewerData
  toolbar?: ReactNode
}

export default function Viewer3D({ data, toolbar }: Props) {
  const geom = useMemo(() => buildGeometry(data), [data])

  const [mode, setMode] = useState<ColorMode>('depth')
  const [cut, setCut] = useState(1000)
  const [shown, setShown] = useState(data.n)
  const [playing, setPlaying] = useState(false)
  const [speedSlider, setSpeedSlider] = useState(() => sliderFromSpeed(Math.max(1, data.n / 10), data.n))
  const speed = speedFromSlider(speedSlider, data.n)

  const canvasRef = useRef<HTMLCanvasElement>(null)
  const tipRef = useRef<HTMLDivElement>(null)
  const view = useRef<View>(initialView())
  const frame = useRef<Frame | null>(null)
  const sprites = useRef({ key: '', cache: new Map<string, HTMLCanvasElement>() })
  const drag = useRef({ active: false, x: 0, y: 0, pan: false })
  const pending = useRef(0)
  const playFrom = useRef(1)
  const speedRef = useRef(speed)

  const draw = useCallback(() => {
    const canvas = canvasRef.current
    const ctx = canvas?.getContext('2d')
    if (!canvas || !ctx) return

    const dpr = window.devicePixelRatio || 1
    const w = canvas.clientWidth
    const h = canvas.clientHeight
    if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
      canvas.width = Math.round(w * dpr)
      canvas.height = Math.round(h * dpr)
    }
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0)
    ctx.clearRect(0, 0, w, h)

    const n = data.n
    if (!frame.current || frame.current.sx.length !== n) {
      frame.current = {
        sx: new Float32Array(n), sy: new Float32Array(n), sz: new Float32Array(n),
        order: new Uint32Array(n), drawn: 0, scale: 1,
      }
    }
    const f = frame.current
    const { r, zoom, panX, panY } = view.current
    const { x, y, z, rmax } = geom
    const scale = (zoom * 0.46 * Math.min(w, h)) / rmax
    // The cut-away hides everything nearer than cutZ.
    const cutZ = rmax - 2 * rmax * (cut / 1000)

    let k = 0
    for (let i = 0; i < shown; i++) {
      const depth = r[6] * x[i] + r[7] * y[i] + r[8] * z[i]
      if (depth < cutZ) continue
      f.sx[i] = w / 2 + panX + scale * (r[0] * x[i] + r[1] * y[i] + r[2] * z[i])
      f.sy[i] = h / 2 + panY - scale * (r[3] * x[i] + r[4] * y[i] + r[5] * z[i])
      f.sz[i] = depth
      f.order[k++] = i
    }
    f.drawn = k
    f.scale = scale

    // Farthest (largest depth) first.
    const order = f.order.subarray(0, k)
    order.sort((a, b) => f.sz[b] - f.sz[a])

    const px = 2 * scale * dpr
    const d = 2 * scale
    const z0 = Math.max(cutZ, -rmax) // fog spans only what is visible
    const spriteKey = String(Math.ceil(px))
    if (sprites.current.key !== spriteKey) sprites.current = { key: spriteKey, cache: new Map() }
    const cache = sprites.current.cache

    for (let q = 0; q < k; q++) {
      const i = order[q]
      const fog = Math.max(0, Math.min(FOG_LEVELS - 1, Math.floor(((f.sz[i] - z0) / (rmax - z0)) * FOG_LEVELS)))
      const color = mode === 'depth' ? DEPTH_COLOUR : SEQ[colorStep(i, mode, geom, data.contacts, n, SEQ.length)]
      const key = `${color}|${fog}`
      let sprite = cache.get(key)
      if (!sprite) {
        sprite = makeSprite(color, fog, px)
        cache.set(key, sprite)
      }
      ctx.drawImage(sprite, f.sx[i] - scale, f.sy[i] - scale, d, d)
    }
  }, [data, geom, cut, shown, mode])

  // Event handlers always call the latest draw through this ref.
  const drawRef = useRef(draw)
  const requestDraw = useCallback(() => {
    if (pending.current) return
    pending.current = requestAnimationFrame(() => {
      pending.current = 0
      drawRef.current()
    })
  }, [])

  useEffect(() => {
    drawRef.current = draw
    requestDraw()
  }, [draw, requestDraw])

  // Redraw when the canvas changes size.
  useEffect(() => {
    const canvas = canvasRef.current
    if (!canvas) return
    const observer = new ResizeObserver(() => requestDraw())
    observer.observe(canvas)
    return () => observer.disconnect()
  }, [requestDraw])

  // Scroll to zoom (needs a non-passive listener to stop page scrolling).
  useEffect(() => {
    const canvas = canvasRef.current
    if (!canvas) return
    const onWheel = (e: WheelEvent) => {
      e.preventDefault()
      const v = view.current
      v.zoom = Math.max(0.2, Math.min(40, v.zoom * Math.exp(-e.deltaY * 0.0012)))
      requestDraw()
    }
    canvas.addEventListener('wheel', onWheel, { passive: false })
    return () => canvas.removeEventListener('wheel', onWheel)
  }, [requestDraw])

  // The replay reads the speed through a ref, so moving the speed
  // slider takes effect immediately, even mid-replay.
  useEffect(() => {
    speedRef.current = speed
  }, [speed])

  // Growth replay: add monomers at the chosen speed until all are shown.
  useEffect(() => {
    if (!playing) return
    const n = data.n
    let position = playFrom.current
    let last = performance.now()
    let raf = 0
    const step = (t: number) => {
      position = Math.min(n, position + (speedRef.current * (t - last)) / 1000)
      last = t
      setShown(Math.max(1, Math.floor(position)))
      if (position < n) raf = requestAnimationFrame(step)
      else setPlaying(false)
    }
    raf = requestAnimationFrame(step)
    return () => cancelAnimationFrame(raf)
  }, [playing, data.n])

  const hideTip = () => {
    if (tipRef.current) tipRef.current.style.display = 'none'
  }

  const hover = (mx: number, my: number) => {
    const f = frame.current
    const tip = tipRef.current
    const canvas = canvasRef.current
    if (!f || !tip || !canvas) return

    // Frontmost monomer under the cursor; hit target never smaller than 4 px.
    const hit = Math.max(f.scale, 4)
    let best = -1
    for (let q = f.drawn - 1; q >= 0; q--) {
      const i = f.order[q]
      const dx = f.sx[i] - mx
      const dy = f.sy[i] - my
      if (dx * dx + dy * dy <= hit * hit) {
        best = i
        break
      }
    }
    if (best < 0) {
      hideTip()
      return
    }

    const p = data.positions
    tip.innerHTML =
      `<b>Monomer ${best + 1}</b>` +
      `<div>Contacts: ${data.contacts[best]}</div>` +
      `<div>Distance from center: ${geom.rad[best].toFixed(2)} ${A0_HTML}</div>` +
      `<div>x, y, z: ${p[3 * best].toFixed(2)}, ${p[3 * best + 1].toFixed(2)}, ${p[3 * best + 2].toFixed(2)}</div>`
    tip.style.display = 'block'
    const left = Math.min(mx + 14, canvas.clientWidth - tip.offsetWidth - 6)
    const top = Math.min(my + 14, canvas.clientHeight - tip.offsetHeight - 6)
    tip.style.left = `${left}px`
    tip.style.top = `${top}px`
  }

  const onPointerDown = (e: ReactPointerEvent<HTMLCanvasElement>) => {
    drag.current = { active: true, x: e.clientX, y: e.clientY, pan: e.shiftKey }
    e.currentTarget.setPointerCapture(e.pointerId)
    hideTip()
  }

  const onPointerMove = (e: ReactPointerEvent<HTMLCanvasElement>) => {
    const g = drag.current
    if (g.active) {
      const dx = e.clientX - g.x
      const dy = e.clientY - g.y
      g.x = e.clientX
      g.y = e.clientY
      const v = view.current
      if (g.pan) {
        v.panX += dx
        v.panY += dy
      } else {
        v.r = rotate(v.r, dx * 0.008, dy * 0.008)
      }
      requestDraw()
      return
    }
    const rect = e.currentTarget.getBoundingClientRect()
    hover(e.clientX - rect.left, e.clientY - rect.top)
  }

  const onPointerUp = () => {
    drag.current.active = false
  }

  const onPlay = () => {
    if (playing) {
      setPlaying(false)
      return
    }
    playFrom.current = shown >= data.n ? 1 : shown
    setShown(playFrom.current)
    setPlaying(true)
  }

  const onReset = () => {
    view.current = initialView()
    setCut(1000)
    requestDraw()
  }

  const legend: { title: ReactNode; lo: string; hi: string } = {
    depth: { title: 'Depth (faded = farther)', lo: 'near', hi: 'far' },
    contacts: { title: 'Contacts per monomer', lo: String(geom.cmin), hi: String(geom.cmax) },
    order: { title: 'Growth order', lo: 'first', hi: 'last' },
    radius: { title: <>Distance from center (<Tex tex="a_0" />)</>, lo: '0', hi: geom.rmax.toFixed(1) },
  }[mode]
  const legendStops = mode === 'depth' ? [DEPTH_COLOUR, '#ffffff'] : SEQ

  return (
    <div className="viewer">
      <div>
        {toolbar}{' '}
        <label>
          Color{' '}
          <select value={mode} onChange={(e: ChangeEvent<HTMLSelectElement>) => setMode(e.target.value as ColorMode)}>
            <option value="depth">depth</option>
            <option value="contacts">contacts</option>
            <option value="order">growth order</option>
            <option value="radius">distance from center</option>
          </select>
        </label>{' '}
        <label>
          Cut-away{' '}
          <input type="range" min={0} max={1000} value={cut} onChange={(e: ChangeEvent<HTMLInputElement>) => setCut(Number(e.target.value))} />
        </label>{' '}
        <label>
          Monomers{' '}
          <input
            type="range"
            min={1}
            max={data.n}
            value={shown}
            onChange={(e: ChangeEvent<HTMLInputElement>) => {
              setPlaying(false)
              setShown(Number(e.target.value))
            }}
          />{' '}
          {shown.toLocaleString()}
        </label>{' '}
        <button onClick={onPlay}>{playing ? 'Pause' : 'Play growth'}</button>{' '}
        <label>
          Speed{' '}
          <input
            type="range"
            min={0}
            max={SPEED_STEPS}
            value={speedSlider}
            onChange={(e: ChangeEvent<HTMLInputElement>) => setSpeedSlider(Number(e.target.value))}
          />{' '}
          {formatSpeed(speed)} monomers/s
        </label>{' '}
        <button onClick={onReset}>Reset view</button>
      </div>

      <div className="stage">
        <canvas
          ref={canvasRef}
          onPointerDown={onPointerDown}
          onPointerMove={onPointerMove}
          onPointerUp={onPointerUp}
          onPointerLeave={hideTip}
        />
        <div className="legend">
          <div>{legend.title}</div>
          <div className="legend-bar" style={{ background: `linear-gradient(90deg, ${legendStops.join(', ')})` }} />
          <div className="legend-ends">
            <span>{legend.lo}</span>
            <span>{legend.hi}</span>
          </div>
        </div>
        <div className="help">drag: rotate · shift-drag: pan · scroll: zoom</div>
        <div ref={tipRef} className="tooltip" />
      </div>
    </div>
  )
}