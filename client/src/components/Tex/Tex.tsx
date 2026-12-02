import katex from 'katex'
import 'katex/dist/katex.min.css'

interface Props {
  tex: string
}

export default function Tex({ tex }: Props) {
  const html = katex.renderToString(tex, { throwOnError: false })
  return <span dangerouslySetInnerHTML={{ __html: html }} />
}