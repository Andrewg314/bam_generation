export interface Stats {
  n: number
  porosity: number
  filling_factor: number
  R_abc: number
  a_eff: number
  R_g: number
  semi_axes: [number, number, number]
  contacts_mean: number
  contacts_min: number
  min_separation: number
}

interface Props {
  data: Stats
}

export default function StatsPanel({ data }: Props) {
  const rows: [string, string][] = [
    ['Monomers', data.n.toLocaleString()],
    ['Porosity P', data.porosity.toFixed(4)],
    ['Filling factor f', data.filling_factor.toFixed(4)],
    ['R_abc', `${data.R_abc.toFixed(2)} a₀`],
    ['a_eff', `${data.a_eff.toFixed(2)} a₀`],
    ['Radius of gyration', `${data.R_g.toFixed(2)} a₀`],
    ['Semi-axes a, b, c', data.semi_axes.map((v) => v.toFixed(1)).join(', ')],
    ['Contacts per monomer', `mean ${data.contacts_mean.toFixed(2)}, min ${data.contacts_min}`],
    ['Min separation', `${data.min_separation.toFixed(6)} a₀`],
  ]

  return (
    <div>
      <h2>Shape statistics</h2>
      <table>
        <tbody>
          {rows.map(([label, value]) => (
            <tr key={label}>
              <th>{label}</th>
              <td>{value}</td>
            </tr>
          ))}
        </tbody>
      </table>
      <p>
        P = 1 − (a_eff / R_abc)³, as defined by Shen, Draine &amp; Johnson (2008). Lengths in monomer radii a₀.
      </p>
    </div>
  )
}
