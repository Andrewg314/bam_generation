import { useEffect, useRef, useState } from 'react'
import type { ChangeEvent } from 'react'
import Viewer3D from './components/Viewer3D/Viewer3D'
import type { ViewerData } from './components/Viewer3D/Viewer3D'
import './App.css'

/** One entry of data/manifest.json, written by export_data.py. */
interface ManifestEntry {
  name: string
  file: string
}

interface Manifest {
  aggregates: ManifestEntry[]
}

/** One data/<name>.json file, written by export_data.py. */
interface Aggregate extends ViewerData {
  name: string
}

// export_data.py writes into public/data, which Vite serves at /data.
const DATA_URL = `${import.meta.env.BASE_URL}data/`

export default function App() {
  const [manifest, setManifest] = useState<Manifest | null>(null)
  const [error, setError] = useState<string | null>(null)
  const [active, setActive] = useState<string | null>(null)
  const [loaded, setLoaded] = useState<Record<string, Aggregate>>({})
  const requested = useRef(new Set<string>())

  // Load the list of exported aggregates.
  useEffect(() => {
    fetch(`${DATA_URL}manifest.json`)
      .then((res) => {
        // Vite answers a missing file with index.html, so check it is JSON.
        const isJson = res.headers.get('content-type')?.includes('json')
        if (!res.ok || !isJson) throw new Error('No exported aggregates found (data/manifest.json is missing).')
        return res.json() as Promise<Manifest>
      })
      .then((m) => {
        setManifest(m)
        setActive(m.aggregates[0]?.name ?? null)
      })
      .catch((e: unknown) => setError(String(e)))
  }, [])

  // Load each aggregate the first time it is selected.
  useEffect(() => {
    const entry = manifest?.aggregates.find((e) => e.name === active)
    if (!entry || requested.current.has(entry.name)) return
    requested.current.add(entry.name)
    fetch(`${DATA_URL}${entry.file}`)
      .then((res) => {
        if (!res.ok) throw new Error(`${entry.file}: ${res.status} ${res.statusText}`)
        return res.json() as Promise<Aggregate>
      })
      .then((a) => setLoaded((prev) => ({ ...prev, [entry.name]: a })))
      .catch((e: unknown) => setError(String(e)))
  }, [manifest, active])

  if (error) {
    return (
      <div>
        <h1>Could not load aggregate data</h1>
        <p>{error}</p>
        <p>
          Export aggregates into this app's <code>public/data</code> folder first:
        </p>
        <pre>python server/export_data.py &lt;fastmm_file&gt; --outdir client/public/data</pre>
      </div>
    )
  }

  if (!manifest) {
    return <p>Loading…</p>
  }

  const activeData = active ? loaded[active] : undefined

  const picker = (
    <label>
      Aggregate{' '}
      <select value={active ?? ''} onChange={(e: ChangeEvent<HTMLSelectElement>) => setActive(e.target.value)}>
        {manifest.aggregates.map((e) => (
          <option key={e.name} value={e.name}>
            {e.name}
          </option>
        ))}
      </select>
    </label>
  )

  return (
    <div className="app">
      {activeData ? (
        <Viewer3D key={activeData.name} data={activeData} toolbar={picker} />
      ) : (
        <p>
          {picker} Loading {active}…
        </p>
      )}
    </div>
  )
}
