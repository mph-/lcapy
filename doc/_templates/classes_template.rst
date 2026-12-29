{{ fullname | escape | underline}}

.. currentmodule:: {{ module }}

.. autoclass:: {{ objname }}
   :members:
   :show-inheritance:
   {% if attributes %}
   :exclude-members: {{ attributes | join(', ') }}
   {% endif %}

   {% if attributes %}
   .. rubric:: Attributes

   {% for item in attributes %}
   {% if item == objname %}
   .. autoproperty:: {{ fullname }}.{{ item }}
   {% else %}
   .. autoattribute:: {{ fullname }}.{{ item }}
   {% endif %}
   {%- endfor %}
   {% endif %}
