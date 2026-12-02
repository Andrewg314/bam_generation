import './AggregateList.css'

export interface ListEntry {
  name: string
  n: number
  porosity: number
}

interface Props {
  entries: ListEntry[]
  colours: (string | null)[]
  active: string | null
  charted: string[]
  onSelect: (name: string) => void
  onToggleCharted: (name: string) => void
}

export default function AggregateList({ entries, colours, active, charted, onSelect, onToggleCharted }: Props) {
  const maxCharted = colours.filter(Boolean).length

  return (
    <div>
      <h2>Aggregates</h2>
      <p>Select one to view it in 3D. Tick "chart" to include it in the charts.</p>
      <ul>
        {entries.map((e, i) => {
          const colour = colours[i]
          return (
            <li key={e.name}>
              <label>
                <input
                  type="radio"
                  name="active-aggregate"
                  checked={e.name === active}
                  onChange={() => onSelect(e.name)}
                />{' '}
                {e.name}
              </label>{' '}
              (N {e.n.toLocaleString()}, P {e.porosity.toFixed(3)}){' '}
              <label title={colour === null ? `Charts show at most ${maxCharted} aggregates` : undefined}>
                <input
                  type="checkbox"
                  checked={charted.includes(e.name)}
                  disabled={colour === null}
                  onChange={() => onToggleCharted(e.name)}
                />{' '}
                {colour !== null && <i className="swatch" style={{ background: colour }} />} chart
              </label>
            </li>
          )
        })}
      </ul>
    </div>
  )
}
